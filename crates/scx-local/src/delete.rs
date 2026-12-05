// Written for solidcorex. Apache-2.0.
//! Faces deleted and the gap closed by their neighbours (research 78 LO5, §2.6):
//! [`delete_faces`].
//!
//! With `G` the deleted faces and `N` the faces left that share an edge with them, the
//! neighbours' uses of edges on `G` chain into closed gap cycles, one or more per connected
//! piece of `G`. A piece closes in one of these ways, each exact:
//!
//! - **Loop drop.** Every cycle of the piece is a whole loop of one neighbour and that loop
//!   is a hole of it (a boss's foot, a pocket's or hole's rim): the loop is taken off and the
//!   neighbour's own surface covers the gap. No geometry is computed, so the neighbour may be
//!   any surface.
//! - **Collapse.** The piece has one cycle running over three or four distinct analytic or
//!   NURBS neighbours, with one spoke edge (not on `G`) at each junction between two runs. Three
//!   neighbours meet at one point: the junctions merge there and the spokes extend to it.
//!   Four neighbours close to an edge: for each pair of opposite neighbours `(n_t, n_t+2)`
//!   the two junction pairs move to where the spokes meet the opposite face, and the new
//!   edge is the closed-form intersection of the pair through both points. Exactly one
//!   pair must close; two is [`DeleteUnsupported::Ambiguous`] and none is
//!   [`DeleteRefusal::GapDoesNotClose`]. A chamfer and a frustum's top close so.
//! - **Lens.** The cycle runs over two neighbours whose junctions' spokes are two edges of
//!   one closed curve the deleted face cut short (a flat across a cylinder's rim): one spoke
//!   runs on along the curve to the other's junction ([`lens`]).
//! - **Ring** (LO6). The piece has two cycles of one closed edge each, on two distinct
//!   analytic neighbours (a ring round's rails): they close to one closed edge, the closed
//!   piece of the neighbours' closed-form section nearest the gap, and the two cycles'
//!   vertices merge on it, each carrying at most one spoke (a seam) along.
//! - **Split ring** (`CO34b`). A ring round split by seams into `n >= 2` faces: two cycles of
//!   `n` edges each, on two distinct analytic neighbours, whose vertices the round's cross
//!   edges pair one to one. The neighbours close to the same closed piece of their section
//!   as a ring's, cut at the `n` junctions, where each pair of vertices merges (on a spoke's
//!   hit with the other neighbour, else at their midpoint's foot) and each rail is replaced by
//!   the new edge between its ends' junctions.
//! - **Seam in a run** (PF645, #23106). A collapse's run may hold a vertex its own face's seam
//!   ends on (a cylinder wall a notch cuts): the seam is carried along its line to the new
//!   edge, which is cut there.
//! - **Ring with holes** (PF646, PF677, #23106). A rim round that holes cut has a cycle for
//!   each hole through it alone, and a rail broken by the wall's arcs where a hole lies across
//!   that rail. The side and the top close to the sharp rim as a ring's neighbours do, and
//!   each hole wall runs on to the one of them it comes out through ([`mouths`]).
//! - **Fuse** (LO12). Where a four-run collapse has no meeting pair, or a ring's neighbours'
//!   section is the whole surface, because the two neighbours are one surface (decided
//!   exactly on their stored numbers: one plane, one cylinder or one cone, however their
//!   frames are placed), they become one face: a collapse's other two neighbours take a new
//!   edge straight on along their spokes, and the far neighbour of the pair takes those edges
//!   and the near one's run in place of its own; a ring keeps one rail, which the other
//!   neighbour takes in place of its own, its seam run on to the kept vertex. The fused faces
//!   take one stored surface and the heal merges them across the kept edges. Surfaces meant
//!   to be one but rounded apart are not one, and the gap stays refused.
//! - **Continued neighbours.** A collapse's NURBS neighbour is continued past its domain
//!   before its meets are sought, as the pin's fillet removal grows a face
//!   (`blend/fillet_removal.rs`, `grow_face`, `intersect_tangent_surfaces`): its domain grows
//!   by twice its length each way (the pin's `expand_relative(2.0)`) and its end pieces'
//!   polynomials run on over the growth ([`scx_surface::extend`], exact). The continued
//!   surface is the one the meets are traced on and the one the face keeps; a refused
//!   extension leaves the surface as it was. Edges on a continued or NURBS surface take
//!   fitted pcurves.
//!
//! The predicate of §2.6 (a closure through other faces needs the Boolean branch) is checked
//! conservatively: a face outside `G` and `N` whose box meets the closing patch's box (the
//! deleted faces' boxes, a NURBS one's met with its control points' box over its uv box
//! (`gap_box`), the new points and the new edge) is
//! [`DeleteUnsupported::MeetsOtherFaces`], unless it is a polygon certified clear of the heal
//! (`clears`), a cylinder wider than the heal (`beyond`), or a face whose exact NURBS image
//! keeps out of the heal's boxes patch by patch on its control net (`net_apart`, the pin's
//! patch validation). A collapse's NURBS spoke runs on along its two faces' meet past its
//! knots (`run_on`). The exact geometry reuses LO3's engine: the
//! closed-form section of two surfaces, the curve-surface hit nearest the old point, and an
//! edge's interval between moved ends (refused where the ends cross).
//!
//! Every edge of `G` goes, every vertex left on no edge goes, the touched neighbours get
//! exact pcurves ([`Draft::write_pcurves`](scx_brep::Draft::write_pcurves)), the spokes and
//! the new edge are healed across and the draft finishes.
//!
//! [`Rebuild::PlanarCap`] (for [`crate::defeature`]) asks instead that each cycle be capped by
//! its plane: a cycle off every plane is [`DeleteRefusal::LoopNotPlanar`], a cap on a plane
//! neighbour's own plane is its loop dropped, and any other cap is a new plane face on the gap
//! edges (`capped`); a face whose box meets a capped piece's is named. The result contract is not run
//! (research 78 R11). The input is read only.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Raise, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, FaceSide, LoopRecord,
    ShellId, UseGeom, VertexId, VertexRecord,
};
use scx_curve::Curve;
use scx_curve::plane_of::PlaneError;
use scx_num::budget::Budget;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::patch_tree::patch_box;
use scx_ssi::analytic::Contact;
use scx_surface::{Plane, Surface};

use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
use crate::reach::SupportReach;
use crate::replace::{
    NewCurve, ReplaceRefusal, ReplaceUnsupported, Work, absent, is_analytic, uses_within,
};

mod lens;
mod mouths;
mod rebuild;

/// Nothing is skipped by a deletion: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Deleted {}

/// Why a gap does not close.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NoClosure {
    /// The neighbours do not meet where the gap could close: parallel or missing meets, a
    /// spoke that would run backwards, or a new edge through neither point.
    NoMeet,
    /// The cycle is a neighbour's outer loop: dropping it leaves the face unbounded.
    OuterBoundary,
    /// The cycle is one circle round a cylinder neighbour's axis (the wall of a deleted
    /// cap): the cylinder runs on without end past it, so nothing closes the gap.
    Unbounded,
}

/// Why a deletion is refused: the input asks for a gap that cannot be closed.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum DeleteRefusal {
    /// A retained face crosses, or touches at a point, a surface the heal extends, inside the
    /// patch's reach: the healed body would have the face through its own new face (or a
    /// pinch where a point of it meets the new face). Named for the least such face.
    PatchIntersectsFace {
        /// The face the patch meets.
        face: FaceId,
    },
    /// A retained face lies wholly inside the material the heal adds: the healed body would
    /// swallow it. Named for the least such face.
    PatchEnclosesFace {
        /// The face the patch swallows.
        face: FaceId,
    },
    /// The faces' gap does not close by its neighbours alone.
    GapDoesNotClose {
        /// The deleted faces of the piece, ascending.
        faces: Vec<FaceId>,
        /// Why.
        why: NoClosure,
    },
    /// The faces share an edge with no face left: they are whole shells.
    NoNeighbours,
    /// A face is listed twice: a selection built twice is taken as a caller's mistake.
    RepeatedFace {
        /// The face.
        face: FaceId,
    },
    /// The faces are rounds of one tangent chain that runs on into a round left in the
    /// body: the gap does not close until every round of the chain goes too (the pin's
    /// fillet-chain removal refuses a band whose end is tangent to an unselected round,
    /// `blend/fillet_removal/chain.rs`, `AdjacentEdgesTangent`). Named for the least
    /// such round left.
    IncompleteChain {
        /// A round of the chain that is not among the faces.
        face: FaceId,
    },
    /// The reach given a ring's supports does not close its gap (`PT39`, the pin's
    /// `InsufficientAnnularReach`): each support with the reach given and a reach that,
    /// with the other's, is enough ([`crate::delete_faces_within`]).
    InsufficientReach {
        /// The deleted faces of the piece, ascending.
        faces: Vec<FaceId>,
        /// The supports given a reach (a ring's two; a collapse's run faces), ascending by
        /// face.
        supports: Vec<SupportReach>,
    },
    /// A reach that is not a length of zero or more.
    BadReach {
        /// The face it was given.
        face: FaceId,
    },
    /// A planar cap is asked for and a gap cycle does not lie in a plane (the pin's
    /// `DefeatureFailure::LoopNotPlanar`): no plane holds the cycle's edges within the
    /// intersection tolerance, shown on their control hulls ([`scx_curve::plane_of`]).
    LoopNotPlanar {
        /// The deleted faces of the piece, ascending.
        faces: Vec<FaceId>,
    },
    /// A feature's loop edge does not part the faces reached from its seed from the rest
    /// ([`crate::Feature::bounded_by`], the pin's `LoopDoesNotSplitBody`): it has other than
    /// two fins, or both lie on one side.
    LoopDoesNotSplit {
        /// The edge.
        edge: EdgeId,
    },
}

/// What a deletion does not heal yet.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DeleteUnsupported {
    /// A piece's gap runs over other than three or four neighbours in one cycle (a slot
    /// end over five, a ring groove over two), and is not a ring of two single-edge cycles
    /// nor a lens whose two spokes lie on one closed curve.
    NeighbourCount {
        /// The deleted faces of the piece.
        faces: Vec<FaceId>,
        /// The runs of the cycle.
        count: usize,
    },
    /// A piece has several cycles and not all of them are whole hole loops.
    MixedLoops {
        /// The deleted faces of the piece.
        faces: Vec<FaceId>,
    },
    /// A neighbour comes twice round one cycle.
    RepeatedNeighbour {
        /// The face.
        face: FaceId,
    },
    /// A junction with other than one spoke between its two runs, or a vertex inside a run
    /// with an edge off the gap.
    Junction {
        /// The vertex.
        vertex: VertexId,
    },
    /// Two gap uses start at one vertex, or a chain does not close.
    Pinched {
        /// The vertex.
        vertex: VertexId,
    },
    /// A collapsing neighbour is on a surface that is neither analytic nor NURBS (a procedural one).
    Surface {
        /// The face.
        face: FaceId,
    },
    /// A hole loop whose sense does not show (a loop round a cylinder, an unproved area).
    LoopSense {
        /// The face.
        face: FaceId,
    },
    /// Faces outside the gap meet the closing patch's box: the Boolean branch (§2.6, Q3).
    MeetsOtherFaces {
        /// The faces, ascending.
        faces: Vec<FaceId>,
    },
    /// Both pairs of opposite neighbours close the gap.
    Ambiguous {
        /// The deleted faces of the piece.
        faces: Vec<FaceId>,
    },
    /// Two pieces share a junction, a spoke or a loop.
    Interacting {
        /// A face of the second piece.
        face: FaceId,
    },
    /// The new edge's surfaces meet tangent.
    TangentMeet {
        /// A gap edge of the face pair.
        edge: EdgeId,
    },
    /// An edge with other than two fins.
    NonManifold {
        /// The edge.
        edge: EdgeId,
    },
    /// A planar cap whose cycle's edges have no control hull to show a plane on (a weight
    /// not positive), or whose plane's tests overflow.
    PlanarCap {
        /// The deleted faces of the piece, ascending.
        faces: Vec<FaceId>,
    },
}

/// How a deletion closes its gap: the pin's base rebuild type (`blend/feature_executive.rs`,
/// `RebuildBrepType`), for [`crate::defeature`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum Rebuild {
    /// The neighbours run on to close it (module docs), the pin's `ExtendSurface`.
    #[default]
    Extend,
    /// Each gap cycle is capped by the plane it lies in, the pin's `PlanarCap`: a cycle off
    /// every plane is [`DeleteRefusal::LoopNotPlanar`]. A cap on a plane neighbour's own
    /// plane, the cycle a whole loop of it, is that loop dropped; any other is a new face.
    PlanarCap,
}

/// `body` less `faces`, the gap closed by the neighbours (module docs).
///
/// `faces` may come in any order, each once. The work in the report is the
/// closed-form surface intersections plus the curve-surface intersections made.
///
/// # Errors
///
/// - [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`]
///   and [`LocalRefusal::EveryFace`] as [`remove_faces`](crate::remove_faces);
///   [`LocalRefusal::Delete`] for a gap that does not close or a face listed twice
///   ([`DeleteRefusal`]).
/// - [`LocalCause::WireOrVertex`] for a body with a wire edge or a lone vertex, and
///   [`LocalCause::Delete`] for gaps not healed yet ([`DeleteUnsupported`]).
/// - A [`LocalDefect`] when a stage's own postcondition failed; [`LocalError::Stopped`] when
///   the stop flag was set.
pub fn delete_faces(
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    delete_faces_within(body, faces, &BTreeMap::new(), cx)
}

/// [`delete_faces`] with each face of `reach` grown at most that far (`PT39`, the pin's
/// support extension distance): a ring's supports along their meridians from their rims
/// ([`crate::reach`]'s module docs). A face not in `reach` grows without bound, and one the
/// closure does not grow meets any reach.
///
/// # Errors
///
/// Those of [`delete_faces`]; [`DeleteRefusal::InsufficientReach`] with a reach that is
/// enough, [`DeleteRefusal::BadReach`] for a negative or not finite reach and
/// [`LocalRefusal::NoFace`] for a reach on a face not in `body`.
pub fn delete_faces_within(
    body: &Brep,
    faces: &[FaceId],
    reach: &BTreeMap<FaceId, Length>,
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    delete_by(body, faces, reach, true, Rebuild::Extend, cx)
}

/// [`delete_faces_within`] with the gap closed as `rebuild` says. A reach that is not
/// `strict` bounds only the closures that measure their growth (a ring's); the others take
/// no reach, as though none were given.
pub(crate) fn delete_by(
    body: &Brep,
    faces: &[FaceId],
    reach: &BTreeMap<FaceId, Length>,
    strict: bool,
    rebuild: Rebuild,
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    for (&f, l) in reach {
        if body.face(f).is_none() {
            return Err(LocalRefusal::NoFace(f).into());
        }
        if !(l.mm() >= 0.0 && l.mm().is_finite()) {
            return Err(DeleteRefusal::BadReach { face: f }.into());
        }
    }
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    let mut gone = BTreeSet::new();
    for &f in faces {
        if body.face(f).is_none() {
            return Err(LocalRefusal::NoFace(f).into());
        }
        if !gone.insert(f) {
            return Err(DeleteRefusal::RepeatedFace { face: f }.into());
        }
    }
    if gone.len() == body.faces().len() {
        return Err(LocalRefusal::EveryFace.into());
    }
    let wired = body
        .shells()
        .any(|s| s.wires().next().is_some() || s.lone_vertices().next().is_some());
    if wired {
        return Err(LocalCause::WireOrVertex.into());
    }
    let tol = res.xsect().mm();
    if let Some(wider) = round_junction(body, &gone, tol) {
        gone = wider;
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut budget: Budget = cx.budget();
    let mut work = Work {
        body,
        new: BTreeMap::new(),
        res,
        tol,
        budget: &mut budget,
        stop: cx.stop,
        calls: 0,
        carry: None,
        given: BTreeMap::new(),
        wide: BTreeMap::new(),
        no_wide: false,
        feet: crate::feet::Feet::default(),
        sampled: None,
        noded: Vec::new(),
    };
    // What `apply` refuses is returned as it is; the fallbacks below are for the plan, and for
    // the loops it leaves to be checked once built.
    let made = plan(&mut work, &gone, reach, strict, rebuild)
        .map_err(lift)
        .and_then(|plan| match apply(body, &gone, &plan, cx) {
            Ok(made) => {
                let crossed = plan
                    .apart
                    .iter()
                    .find(|&(&n, _)| !bounds_region(&made.0, n));
                match crossed {
                    None => Ok(Ok(made)),
                    Some((_, &Some(face))) => {
                        Err(DeleteRefusal::PatchIntersectsFace { face }.into())
                    }
                    Some((_, None)) => Err(DeleteUnsupported::MixedLoops {
                        faces: gone.iter().copied().collect(),
                    }
                    .into()),
                }
            }
            Err(e) => Ok(Err(e)),
        });
    let made = match made {
        Ok(made) => made,
        // The grown walls would run through the part: one face between two walls closes
        // by its wedge instead (#23071, [`crate::wedge`]).
        Err(
            e @ LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::PatchIntersectsFace {
                ..
            })),
        ) => {
            let mut one = gone.iter().copied();
            let extend = rebuild == Rebuild::Extend;
            if let (Some(face), None, true, true) =
                (one.next(), one.next(), reach.is_empty() || !strict, extend)
                && let Some(done) =
                    crate::wedge::heal_by_wedge(body, face, |f| out_reversed(body, f), tol, cx)?
            {
                return Ok(done);
            }
            return Err(e);
        }
        Err(e @ LocalError::Unsupported(_)) => {
            return Err(incomplete_chain(body, &gone, cx)?.map_or(e, Into::into));
        }
        Err(e) => return Err(e),
    };
    let calls = work.calls;
    let (made, changes, raised) = made?;
    Ok(Done::new(
        made,
        changes,
        Report::new(Vec::new(), Vec::new(), raised, calls),
    ))
}

/// The faces sharing an edge with `f`, less `f`.
fn adjacent(body: &Brep, f: FaceId) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    if let Some(face) = body.face(f) {
        for u in face.uses() {
            if let Some(e) = body.edge(u.record().edge) {
                out.extend(e.fins().map(|x| x.face).filter(|&x| x != f));
            }
        }
    }
    out
}

/// A ball between three round strips (the pin's kernel `ball_end`, `crates/kernel/src/
/// delete_face.rs`): a sphere face with three neighbours, each a cylinder of its radius whose
/// axis runs through its centre.
fn ball_end(body: &Brep, f: FaceId, tol: f64) -> bool {
    let Some(Surface::Sphere(ball)) = body.face(f).map(scx_brep::Face::surface) else {
        return false;
    };
    let around = adjacent(body, f);
    let c = ball.frame().origin();
    around.len() == 3
        && around.iter().all(|&n| {
            let Some(Surface::Cylinder(q)) = body.face(n).map(scx_brep::Face::surface) else {
                return false;
            };
            let d = c - q.frame().origin();
            let z = q.frame().z().as_vec();
            (q.radius().mm() - ball.radius().mm()).abs() <= tol
                && (d - z * d.dot(z)).length() <= tol
        })
}

/// The pin's round-junction selection (kernel `round_junction_faces`): deleting a straight
/// round strip that ends in rolling-ball corners also deletes those balls, and the other
/// strips at each corner extend to meet. `Some` (the selection with its balls) when every
/// selected face is a ball corner or a cylinder strip with four neighbours, two of them
/// planes it rolls on and each of the others a plane or a ball corner, and some ball is in.
fn round_junction(body: &Brep, gone: &BTreeSet<FaceId>, tol: f64) -> Option<BTreeSet<FaceId>> {
    let mut removed = gone.clone();
    let mut has_corner = false;
    for &f in gone {
        if ball_end(body, f, tol) {
            has_corner = true;
            continue;
        }
        let Some(Surface::Cylinder(q)) = body.face(f).map(scx_brep::Face::surface) else {
            return None;
        };
        let (o, a, r) = (q.frame().origin(), q.frame().z().as_vec(), q.radius().mm());
        let around = adjacent(body, f);
        if around.len() != 4 {
            return None;
        }
        let rolls = |n: &FaceId| {
            matches!(body.face(*n).map(scx_brep::Face::surface), Some(Surface::Plane(pl))
            if {
                let nz = pl.frame().z().as_vec();
                nz.dot(a).abs() * r <= tol
                    && ((o - pl.frame().origin()).dot(nz).abs() - r).abs() <= tol
            })
        };
        if around.iter().filter(|n| rolls(n)).count() != 2 {
            return None;
        }
        for &end in &around {
            if ball_end(body, end, tol) {
                removed.insert(end);
                has_corner = true;
            } else if !matches!(
                body.face(end).map(scx_brep::Face::surface),
                Some(Surface::Plane(_))
            ) {
                return None;
            }
        }
    }
    has_corner.then_some(removed)
}

/// The pin's chain rule (`DeleteRefusal::IncompleteChain`), asked only of a gap this build
/// does not close: two or more faces, none planar, whose fillet chain (`crate::blend::identify`
/// through each face) holds a round that is not among them.
fn incomplete_chain(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Option<DeleteRefusal>, LocalError> {
    let planar = |f: &FaceId| {
        body.face(*f)
            .is_none_or(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    if gone.len() < 2 || gone.iter().any(planar) {
        return Ok(None);
    }
    let mut left: Option<FaceId> = None;
    let mut seen = BTreeSet::new();
    for &g in gone {
        if seen.contains(&g) {
            continue;
        }
        let crate::blend::Recognised::Found(chain) = crate::blend::identify(body, g, cx)? else {
            continue;
        };
        seen.extend(chain.faces().iter().copied());
        if let Some(&f) = chain.faces().iter().find(|f| !gone.contains(f)) {
            left = Some(left.map_or(f, |l| l.min(f)));
        }
    }
    Ok(left.map(|face| DeleteRefusal::IncompleteChain { face }))
}

/// A neighbour's use of an edge on the gap, read the way out of the material: `sense`,
/// `from` and `to` run as the face's loop would about its outward normal, so the gap's
/// bounds chain end to start whichever way each neighbour's natural normal points (a
/// Boolean result's pocket walls are the tool's faces, material in front). The loop itself
/// runs against `sense` on a face with its material in front ([`out_reversed`]).
#[derive(Clone, Copy, Debug)]
struct Bound {
    face: FaceId,
    lp: usize,
    pos: usize,
    sense: Sense,
    from: VertexId,
    to: VertexId,
}

/// Whether face `f` has its material in front of its natural normal and none behind: its
/// loops then run clockwise about the way out, and its bounds take their uses reversed.
fn out_reversed(body: &Brep, f: FaceId) -> Result<bool, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    Ok(face.shell(FaceSide::Front).region().is_solid()
        && !face.shell(FaceSide::Back).region().is_solid())
}

/// The neighbour's use a bound names, its sense read the way out (as the bound's).
fn bound_use(body: &Brep, b: &Bound) -> Result<EdgeUse, LocalError> {
    let mut u = body
        .face(b.face)
        .and_then(|f| f.record().loops.get(b.lp))
        .and_then(|l| l.uses.get(b.pos))
        .cloned()
        .ok_or(LocalDefect::Boundary)?;
    u.sense = b.sense;
    Ok(u)
}

/// An edge a closure puts into a loop: a new one, by its index into [`Plan::edges`], or one
/// of the gap's own edges kept as the seam between two neighbours that become one face.
#[derive(Clone, Copy, Debug)]
enum Ins {
    New(usize),
    Old(EdgeId),
}

/// One loop's change: the uses taken out, and each closure's edges put where the first use
/// of its run stood (by that position, in order, each with its sense). A loop met by several
/// gaps (a side between two deleted corner rounds) takes one run per gap.
#[derive(Debug, Default)]
struct LoopEdit {
    out: BTreeSet<usize>,
    new: BTreeMap<usize, Vec<(Ins, Sense)>>,
}

/// A new loop of `face`, of new edges alone (each by its index in [`Plan::edges`], with its
/// sense, read the way out).
#[derive(Debug)]
struct NewLoop {
    face: FaceId,
    /// It goes round the face's first loop and takes its place in the face's loop order.
    first: bool,
    uses: Vec<(usize, Sense)>,
}

/// Everything the draft is given.
#[derive(Debug, Default)]
struct Plan {
    /// Loops taken off, by face.
    drops: BTreeMap<FaceId, BTreeSet<usize>>,
    /// Loops edited, by face and loop.
    edits: BTreeMap<(FaceId, usize), LoopEdit>,
    /// Vertices merged, absorbed to survivor.
    merges: BTreeMap<VertexId, VertexId>,
    /// Survivors' new points.
    points: BTreeMap<VertexId, Point3>,
    /// Spokes' new curves, intervals and ends.
    spokes: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// New edges: curve, interval, ends.
    edges: Vec<(Curve, Extent1d, [VertexId; 2])>,
    /// New loops.
    loops: Vec<NewLoop>,
    /// Plane faces whose new loops must be shown to bound a region, and the face whose
    /// clearance rests on it, if one does ([`clears`]).
    apart: BTreeMap<FaceId, Option<FaceId>>,
    /// Neighbours whose loops change shape.
    touched: BTreeSet<FaceId>,
    /// Gap edges kept: each becomes the seam between two neighbours on one surface.
    kept: BTreeSet<EdgeId>,
    /// Edges the heal may join across though no closure moved them (a fused pair's spokes).
    open: BTreeSet<EdgeId>,
    /// Faces that meet a gap only at a ridge junction (their two ridge edges slide along the
    /// ridge line with the junction) or at a kept corner junction: not other faces for the
    /// patch's box test.
    ridges: BTreeSet<FaceId>,
    /// New vertices (a corner closure's meeting point), and the new edges' ends they take:
    /// (index into `edges`, end slot).
    fresh: Vec<(Point3, Vec<(usize, usize)>)>,
    /// Neighbour pairs on one surface (exactly, [`one_surface`]) that become one face: every
    /// face of a connected group takes its least face's surface and the heal merges them.
    fuse: Vec<(FaceId, FaceId)>,
    /// NURBS neighbours continued past their domains ([`continue_nurbs`]): each takes its
    /// continued surface where its new loops leave its own domain.
    wide: BTreeMap<FaceId, Surface>,
    /// Planar caps, each a new face ([`capped`]).
    caps: Vec<Cap>,
}

/// A planar cap: a new plane face over a gap cycle, on its gap edges, which stay.
#[derive(Debug)]
struct Cap {
    /// The plane's frame, its normal the way out once the loop is read ([`apply`]).
    frame: Frame,
    /// The shells on each side: front (the way out), then back.
    sides: [ShellId; 2],
    /// The loop: the gap edges in turn, each used the way the deleted face used it.
    uses: Vec<(EdgeId, Sense)>,
    /// The deleted face along the cycle's first gap edge, named for the cap's refusals.
    of: FaceId,
}

/// The gap cycles of each piece, then the closure of each.
fn plan(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    reach: &BTreeMap<FaceId, Length>,
    strict: bool,
    rebuild: Rebuild,
) -> Result<Plan, LocalError> {
    let body = work.body;
    let bounds = bounds(work, gone)?;
    if bounds.is_empty() {
        return Err(DeleteRefusal::NoNeighbours.into());
    }
    let cycles = cycles(&bounds)?;
    let piece = pieces(body, gone)?;
    let mut by_piece: BTreeMap<usize, Vec<Vec<Bound>>> = BTreeMap::new();
    for c in cycles {
        let first = c.first().copied().ok_or(LocalDefect::Boundary)?;
        let g = gap_face(body, gone, first)?;
        let p = *piece.get(&g).ok_or_else(|| absent(g.into()))?;
        by_piece.entry(p).or_default().push(c);
    }
    let neighbours: BTreeSet<FaceId> = bounds.iter().map(|b| b.face).collect();
    let mut plan = Plan::default();
    for (p, cycles) in &by_piece {
        let faces: Vec<FaceId> = piece
            .iter()
            .filter(|(_, q)| *q == p)
            .map(|(f, _)| *f)
            .collect();
        let caps = plan.caps.len();
        let added = if rebuild == Rebuild::PlanarCap {
            capped(work, &faces, cycles, (reach, strict), &mut plan)?
        } else {
            close(work, &faces, cycles, (reach, strict), &mut plan)?
        };
        let cap = plan.caps.len() > caps;
        let mut hull = *nth(&added.parts, 0)?;
        for p in &added.parts {
            hull = hull.union(*p);
        }
        let mut gap: Option<Extent3d> = None;
        let mut boxes = Vec::with_capacity(faces.len());
        for &g in &faces {
            let b = gap_box(body, g)?;
            hull = hull.union(b);
            gap = Some(gap.map_or(b, |x| x.union(b)));
            boxes.push(b);
        }
        let gap = gap.ok_or(LocalDefect::NoBox)?;
        // A band's reach is its pieces, each deleted face's box with each piece it meets (a
        // strip round a rim, not the box over the whole rim: two pieces that meet one corner
        // round's box from either side reach no farther than each does with it); else the
        // one hull.
        let (zones, gaps) = if added.split {
            let mut zones: Vec<Extent3d> = Vec::new();
            for b in &boxes {
                zones.push(*b);
                zones.extend(
                    added
                        .parts
                        .iter()
                        .filter(|p| !p.are_disjoint(b, 0.0))
                        .map(|p| b.union(*p)),
                );
            }
            zones.extend(
                added
                    .parts
                    .iter()
                    .filter(|p| boxes.iter().all(|b| p.are_disjoint(b, 0.0))),
            );
            (zones, boxes)
        } else {
            (vec![hull], vec![gap])
        };
        let split = added.split;
        let meets_zone =
            |b: &Extent3d, by: f64| !split || zones.iter().any(|z| !b.are_disjoint(z, by));
        // Face boxes are grown by the zone, so two that only touch (an outer wall ending on
        // a neighbour's plane at the patch's height) overlap by twice it; a true overlap
        // under four zones (rounding room) is below the resolution.
        let touch = -4.0 * work.res.zone().mm();
        let ridges = &plan.ridges;
        let others = || {
            body.faces().filter(|f| {
                !gone.contains(&f.id())
                    && !neighbours.contains(&f.id())
                    && !ridges.contains(&f.id())
            })
        };
        // Faces whose boxes meet the hull at all (touching ones too): a face that crosses a
        // surface the heal extends, or touches it at a point of the deleted faces' own box, is named.
        let mut near = Vec::new();
        let mut meets = Vec::new();
        for f in others() {
            let b = f.bounding_box();
            let within = |by: f64| {
                b.as_ref()
                    .is_none_or(|b| !b.are_disjoint(&hull, by) && meets_zone(b, by))
            };
            let core = || added.core.as_ref().zip(b.as_ref());
            if within(0.0) && !core().is_some_and(|(c, b)| c.holds(b, work.tol)) {
                near.push(f.id());
                if within(touch) {
                    meets.push(f.id());
                }
            }
        }
        meets.sort_unstable();
        // A cap is a new face where the deleted ones were: no neighbour moves, so the
        // closures' certificates (each about a neighbour's growth) do not speak for it, and a
        // face whose box meets its piece's is named.
        if cap && !meets.is_empty() {
            return Err(DeleteUnsupported::MeetsOtherFaces { faces: meets }.into());
        }
        // A face the gate names is certified apart from the heal, or it refuses.
        let mut clear = BTreeSet::new();
        if !near.is_empty() {
            let (carriers, every) = carriers(body, cycles, &faces)?;
            let mut rest = near.as_slice();
            while let Some((at, r)) =
                patch_meets(work, rest, &meets, (&carriers, every), &gaps, &zones)?
            {
                let f = *nth(rest, at)?;
                let Some(rests) = clears(body, f, cycles, gone, &hull, work.tol)? else {
                    return Err(r.into());
                };
                clear.insert(f);
                plan.apart.extend(rests.into_iter().map(|n| (n, Some(f))));
                rest = rest.get(at + 1..).unwrap_or_default();
            }
        }
        // A face on a cylinder about a neighbour cylinder's axis, wider than the hull's
        // farthest corner from that axis, is clear of everything the heal adds (CO28: the
        // tube's outer wall round a bore groove).
        let reached: Vec<Extent3d> = if split { zones.clone() } else { vec![hull] };
        for &f in &meets {
            if clear.contains(&f) {
                continue;
            }
            if beyond(body, f, cycles, &hull, work.tol)? {
                clear.insert(f);
            } else if let Some(rests) = clears(body, f, cycles, gone, &hull, work.tol)? {
                clear.insert(f);
                plan.apart.extend(rests.into_iter().map(|n| (n, Some(f))));
            } else if net_apart(work, f, &reached, touch)? {
                clear.insert(f);
            }
        }
        meets.retain(|f| !clear.contains(f));
        if !meets.is_empty() {
            return Err(DeleteUnsupported::MeetsOtherFaces { faces: meets }.into());
        }
    }
    Ok(plan)
}

/// Whether the heal shows no contact with the polygon face `f` (a plane's, every edge a
/// line), though its box meets the heal's (the back wall of a notch across a rim round,
/// #23106: the round's box is the whole rim's). What the heal adds or takes off is bounded by
/// the deleted faces and by what the neighbours round the gap gain or lose, so `f`, with a vertex
/// outside its `hull`, keeps clear of it when it crosses no neighbour's surface there:
///
/// - it lies strictly inside a cylinder or a sphere (convex, so its vertices say it);
/// - it lies on one side of a plane and reaches it only at vertices and edges it shares with
///   that neighbour, none at the gap. Such an edge bounds the neighbour before and after, on
///   the same side, so the neighbour gains or loses nothing at it as long as its new loops
///   bound a region.
///
/// The planes it so rests on, whose loops are checked once built; `None` when it is not
/// shown clear.
fn clears(
    body: &Brep,
    f: FaceId,
    cycles: &[Vec<Bound>],
    gone: &BTreeSet<FaceId>,
    hull: &Extent3d,
    tol: f64,
) -> Result<Option<Vec<FaceId>>, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    // The cheapest test first: most faces a heal meets lie in its hull.
    if face
        .uses()
        .all(|u| hull.contains_point(u.start().point(), tol))
    {
        return Ok(None);
    }
    let polygon = matches!(face.surface(), Surface::Plane(_))
        && face.uses().all(|u| {
            matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && !u
                .start()
                .edges()
                .any(|e| e.fins().any(|x| gone.contains(&x.face)))
        });
    if !polygon {
        return Ok(None);
    }
    let around: BTreeSet<FaceId> = cycles.iter().flatten().map(|b| b.face).collect();
    let mut rests = Vec::new();
    for n in around {
        let nf = body.face(n).ok_or_else(|| absent(n.into()))?;
        let c = Carrier {
            surface: nf.surface().clone(),
            inside: 1.0,
        };
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for u in face.uses() {
            let Some(d) = c.dist(u.start().point()) else {
                return Ok(None);
            };
            (lo, hi) = (lo.min(d), hi.max(d));
        }
        if hi < -tol {
            continue;
        }
        if !matches!(c.surface, Surface::Plane(_)) {
            return Ok(None);
        }
        if lo > tol {
            continue;
        }
        if (lo < -tol) == (hi > tol) {
            return Ok(None);
        }
        let on = |p: Point3| c.dist(p).is_some_and(|d| d.abs() <= tol);
        let shared = face.uses().all(|u| {
            let (s, e) = (u.start(), u.end());
            !on(s.point())
                || (s.edges().any(|x| x.fins().any(|y| y.face == n))
                    && (!on(e.point()) || u.edge().fins().any(|y| y.face == n)))
        });
        if !shared {
            return Ok(None);
        }
        rests.push(n);
    }
    Ok(Some(rests))
}

/// Whether plane face `f` of `made` is shown to bound a region: its edges are lines and
/// circles, and no loop crosses or touches itself or another.
fn bounds_region(made: &Brep, f: FaceId) -> bool {
    let Some(mut loops) = made.face(f).and_then(crate::loops::plane_loops) else {
        return false;
    };
    if loops.is_empty() {
        return false;
    }
    let outer = loops.remove(0);
    scx_planar::Region::new(outer, loops, made.resolution()).is_ok()
}

/// Whether face `f` lies on a cylinder whose axis line is exactly a neighbour cylinder's
/// ([`on_axis`]) and whose radius exceeds, by more than `tol`, the farthest corner of `hull`
/// from that axis: every point of `f` is then outside the hull, so the material the heal adds
/// (bounded by the deleted faces and the patch, so inside their boxes' hull) never reaches it.
fn beyond(
    body: &Brep,
    f: FaceId,
    cycles: &[Vec<Bound>],
    hull: &Extent3d,
    tol: f64,
) -> Result<bool, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Cylinder(q) = face.surface() else {
        return Ok(false);
    };
    let seen: BTreeSet<FaceId> = cycles.iter().flatten().map(|b| b.face).collect();
    for n in seen {
        let nf = body.face(n).ok_or_else(|| absent(n.into()))?;
        let Surface::Cylinder(c) = nf.surface() else {
            continue;
        };
        if on_axis(c.frame(), q.frame()).is_none() {
            continue;
        }
        let (o, z) = (c.frame().origin(), *c.frame().z());
        let far = box_corners(hull)
            .iter()
            .map(|p| {
                let d = *p - o;
                (d - z * d.dot(z)).length()
            })
            .fold(0.0_f64, f64::max);
        if q.radius().mm() > far + tol {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether face `f` keeps out of every box of `reached` grown by `by` (a negative `by`, as
/// the box gate's, takes a contact of a few zones for none), shown on the exact NURBS image of
/// its surface over its box: with every weight positive, each patch lies in the box of its
/// control points ([`scx_nurbs_surface::patch_tree`]), so a patch whose box keeps out keeps
/// out. A patch whose box does not is split in halves both ways and tried again; a point of
/// the surface inside a box, or a piece no wider than the zone that still meets one, means
/// the face is not shown apart (`false`). Each patch box read charges one unit of the
/// operation's budget, and running out is not apart. The material the heal adds or takes
/// off lies in those boxes (the deleted faces' and the patch's), so a face apart from them
/// meets none of it, whatever its kind (the pin builds the patch and never rejects it on a
/// contact, `SmFeatureExecutive::ValidatePatch`, WR-640).
fn net_apart(
    work: &mut Work<'_, '_>,
    f: FaceId,
    reached: &[Extent3d],
    by: f64,
) -> Result<bool, LocalError> {
    let face = work.body.face(f).ok_or_else(|| absent(f.into()))?;
    let Some(over) = face.uv_box() else {
        return Ok(false);
    };
    let s = face.surface();
    let over = match s {
        Surface::Nurbs(n) => match over.intersect(n.domain()) {
            Some(x) => x,
            None => return Ok(false),
        },
        other => crate::blend::one_turn(other, over),
    };
    let Ok(image) = s.to_nurbs(&over) else {
        return Ok(false);
    };
    let zone = work.res.zone().mm();
    let Some(grown) = reached
        .iter()
        .map(|z| z.expanded(by))
        .collect::<Option<Vec<Extent3d>>>()
    else {
        return Ok(false);
    };
    let inside = |p: Point3| grown.iter().any(|z| z.contains_point(p, 0.0));
    let mut todo = vec![image];
    while let Some(piece) = todo.pop() {
        if work.stop.check().is_err() {
            return Err(LocalError::Stopped);
        }
        let (ku, kv) = (piece.knots(ParamAxis::U), piece.knots(ParamAxis::V));
        for &[su, sv] in piece.patch_tree().patches() {
            if work.budget.charge(1).is_err() {
                return Ok(false);
            }
            let b = patch_box(&piece, su, sv);
            if b.weights[0].partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
                return Ok(false);
            }
            let (lo, hi) = (b.bbox.lo, b.bbox.hi);
            let Some(pb) = Extent3d::hull([
                Point3::new(lo[0], lo[1], lo[2]),
                Point3::new(hi[0], hi[1], hi[2]),
            ]) else {
                return Ok(false);
            };
            if grown.iter().all(|z| pb.are_disjoint(z, 0.0)) {
                continue;
            }
            let (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) =
                (ku.get(su), ku.get(su + 1), kv.get(sv), kv.get(sv + 1))
            else {
                return Ok(false);
            };
            let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
            if inside(s.point(Point2::new(um, vm))) {
                return Ok(false);
            }
            if pb.max_length() <= zone {
                return Ok(false);
            }
            for (a, c) in [(u0, um), (um, u1)] {
                for (d, e) in [(v0, vm), (vm, v1)] {
                    let Some(q) = Extent1d::new(a, c).zip(Extent1d::new(d, e)) else {
                        return Ok(false);
                    };
                    match piece.restrict(&Extent2d::from_intervals(q.0, q.1)) {
                        Ok(x) => todo.push(x),
                        Err(_) => return Ok(false),
                    }
                }
            }
        }
    }
    Ok(true)
}

/// A surface the heal extends, as a signed distance (outside positive), and the side of the
/// deleted faces: the material the heal adds lies on that side.
struct Carrier {
    surface: Surface,
    /// `-1.0` or `1.0`: the side the deleted faces' points lie on.
    inside: f64,
}

impl Carrier {
    /// Signed distance of `p` (plane along its normal, cylinder and sphere radially, torus
    /// from its tube's centre circle).
    fn dist(&self, p: Point3) -> Option<f64> {
        match &self.surface {
            Surface::Plane(s) => {
                let f = s.frame();
                Some((p - f.origin()).dot(*f.z()))
            }
            Surface::Cylinder(s) => {
                let f = s.frame();
                let q = p - f.origin();
                let z = *f.z();
                let h = q.dot(z);
                Some((q - z * h).length() - s.radius().mm())
            }
            Surface::Sphere(s) => Some((p - s.frame().origin()).length() - s.radius().mm()),
            Surface::Torus(s) => {
                let f = s.frame();
                let q = p - f.origin();
                let z = *f.z();
                let h = q.dot(z);
                let rho = (q - z * h).length() - s.major().mm();
                Some((rho * rho + h * h).sqrt() - s.minor().mm())
            }
            _ => None,
        }
    }
}

/// The plane, cylinder, sphere and torus neighbours of a piece's cycles, each with the side
/// its deleted faces lie on (taken at the deleted vertex farthest from it), and whether every
/// neighbour is analytic (a NURBS neighbour has no distance here, so no test may rest on
/// every carrier).
fn carriers(
    body: &Brep,
    cycles: &[Vec<Bound>],
    gone: &[FaceId],
) -> Result<(Vec<Carrier>, bool), LocalError> {
    let mut pts = Vec::new();
    for &g in gone {
        pts.extend(face_points(body, g)?);
    }
    let seen: BTreeSet<FaceId> = cycles.iter().flatten().map(|b| b.face).collect();
    let mut out = Vec::new();
    let mut every = true;
    for f in seen {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        every &= is_analytic(face.surface());
        let c = Carrier {
            surface: face.surface().clone(),
            inside: 1.0,
        };
        let far = pts
            .iter()
            .filter_map(|p| c.dist(*p))
            .fold(0.0_f64, |m, d| if d.abs() > m.abs() { d } else { m });
        if far != 0.0 && c.dist(Point3::ORIGIN).is_some() {
            out.push(Carrier {
                inside: far.signum(),
                ..c
            });
        }
    }
    Ok((out, every))
}

/// The first face of `near` the heal's extended surfaces meet inside the patch's reach, if any,
/// with its place in `near`. Certificates only, from the face's own vertices and box: vertices strictly
/// on both sides of a carrier, or one on it and inside the hull, mean the face meets the
/// patch; a face whose box lies strictly on the material side of a carrier, with every
/// vertex there, is swallowed. A face with no certificate is left to the box test.
fn patch_meets(
    work: &Work<'_, '_>,
    near: &[FaceId],
    meets: &[FaceId],
    (carriers, every): (&[Carrier], bool),
    gaps: &[Extent3d],
    zones: &[Extent3d],
) -> Result<Option<(usize, DeleteRefusal)>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    for (at, &f) in near.iter().enumerate() {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let pts = face_points(body, f)?;
        let b = face.bounding_box().ok_or(LocalDefect::NoBox)?;
        let wide = meets.binary_search(&f).is_ok();
        for c in carriers {
            let d: Vec<f64> = pts.iter().filter_map(|p| c.dist(*p)).collect();
            let on_in_hull = pts.iter().zip(&d).any(|(p, d)| {
                d.abs() <= tol
                    && Extent3d::hull([*p, *p])
                        .is_some_and(|e| gaps.iter().any(|g| !e.are_disjoint(g, 0.0)))
            });
            let both = d.iter().any(|&x| x > tol) && d.iter().any(|&x| x < -tol);
            if on_in_hull || (wide && both) || ball_meets(body, f, c, gaps, tol)? {
                return Ok(Some((at, DeleteRefusal::PatchIntersectsFace { face: f })));
            }
            // Wholly on the material side: every corner of the box (the farthest point of a
            // convex distance), and every vertex, strictly inside, and the box within the
            // patch's reach (a bore under a rim band is on the side wall's material side but
            // nowhere near the material the band adds).
            let side = c.inside;
            let corners = box_corners(&b);
            let inner = !d.is_empty()
                && d.iter().all(|&x| x * side > tol)
                && corners
                    .iter()
                    .all(|p| c.dist(*p).is_some_and(|x| x * side > tol))
                && zones
                    .iter()
                    .any(|z| corners.iter().all(|p| z.contains_point(*p, 0.0)));
            if inner && c.inside < 0.0 {
                return Ok(Some((at, DeleteRefusal::PatchEnclosesFace { face: f })));
            }
        }
        // The heal takes material away (every carrier has the deleted faces on its outer
        // side): a face strictly outside every carrier, with its box inside the deleted
        // faces' boxes, lies in the material taken off and would be left floating (the pin's
        // defeature refuses a cavity in a removed bevel, `issue_3218_defeature_limits.rs`).
        let removal = every && !carriers.is_empty() && carriers.iter().all(|c| c.inside > 0.0);
        let corners = box_corners(&b);
        let within = |g: &Extent3d| corners.iter().all(|p| g.contains_point(*p, 0.0));
        if removal && gaps.iter().any(within) {
            let outside = carriers.iter().all(|c| {
                pts.iter()
                    .chain(&corners)
                    .all(|p| c.dist(*p).is_some_and(|x| x > tol))
            });
            if outside {
                return Ok(Some((at, DeleteRefusal::PatchEnclosesFace { face: f })));
            }
        }
    }
    Ok(None)
}

/// Whether face `f` is a whole sphere (each edge collapsed or a seam of `f` alone) that
/// touches or crosses carrier `c` where the heal reaches: its closed-form distance to the
/// carrier's surface within `tol`, and its point nearest that surface in a gap box. Its
/// vertices (the poles) need not be on the carrier, so the vertex certificates miss a touch
/// inside the face (the pin refuses a point contact, `ValidatePatch`, #20656). A plane's,
/// cylinder's or sphere's distance from the ball's centre `d`, with `rho` the centre's distance
/// from the axis or centre (none for a plane) and `big` the carrier's radius, gives the gap
/// `max(|d| - r, r - rho - big)`.
fn ball_meets(
    body: &Brep,
    f: FaceId,
    c: &Carrier,
    gaps: &[Extent3d],
    tol: f64,
) -> Result<bool, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Sphere(ball) = face.surface() else {
        return Ok(false);
    };
    let whole = face.uses().all(|u| {
        matches!(u.edge().shape(), EdgeShape::Collapsed) || u.edge().fins().all(|x| x.face == f)
    });
    if !whole {
        return Ok(false);
    }
    let (o, r) = (ball.frame().origin(), ball.radius().mm());
    let Some(d) = c.dist(o) else {
        return Ok(false);
    };
    // The unit direction in which the carrier's distance grows at the centre, and the
    // centre's distance from its axis or centre with the carrier's radius.
    let (up, inner) = match &c.surface {
        Surface::Plane(s) => (*s.frame().z(), None),
        Surface::Cylinder(s) => {
            let z = *s.frame().z();
            let q = o - s.frame().origin();
            let radial = q - z * q.dot(z);
            (radial, Some((radial.length(), s.radius().mm())))
        }
        Surface::Sphere(s) => {
            let q = o - s.frame().origin();
            (q, Some((q.length(), s.radius().mm())))
        }
        _ => return Ok(false),
    };
    let near = d.abs() - r;
    let gap = inner.map_or(near, |(rho, big)| near.max(r - rho - big));
    if gap > tol {
        return Ok(false);
    }
    // A centre on the axis or at the centre has no nearest point; no certificate then.
    let Some(up) = up.normalized() else {
        return Ok(false);
    };
    let foot = if d > 0.0 { o - up * r } else { o + up * r };
    Ok(gaps.iter().any(|g| g.contains_point(foot, tol)))
}

/// A box holding deleted face `g`: its stored box, met, on a NURBS surface, with the box of
/// that surface's control points restricted to the face's uv box, grown as the stored box is
/// (by the face's accuracy and the zone). With every weight positive the restricted surface
/// lies in its control points' box (the convex-hull property, as [`net_apart`] reads it), and
/// the face lies on it. The stored box encloses the whole uv box at once and can run far past
/// the face along a rolling ball's rails (a top round ending on a corner round, the pin's
/// `issue_3218_defeature_limits.rs`), so a
/// wall beside the round that the heal never reaches would be named.
fn gap_box(body: &Brep, g: FaceId) -> Result<Extent3d, LocalError> {
    let face = body.face(g).ok_or_else(|| absent(g.into()))?;
    let stored = face.bounding_box().ok_or(LocalDefect::NoBox)?;
    let (Surface::Nurbs(n), Some(uv)) = (face.surface(), face.uv_box()) else {
        return Ok(stored);
    };
    // A face on the surface's continuation past its domain is not in the restricted net.
    let d = n.domain();
    if !(d.contains_point(uv.min(), 0.0) && d.contains_point(uv.max(), 0.0)) {
        return Ok(stored);
    }
    let Ok(net) = face.surface().to_nurbs(&uv) else {
        return Ok(stored);
    };
    let positive = |w: &f64| w.partial_cmp(&0.0) == Some(std::cmp::Ordering::Greater);
    if net
        .weights()
        .is_some_and(|w| !w.points().iter().all(positive))
    {
        return Ok(stored);
    }
    let grow = face.accuracy().map_or(0.0, |a| a.length().mm()) + body.resolution().zone().mm();
    let points = net.points().points().iter();
    let tight = Extent3d::hull(points.map(|p| Point3::new(p[0], p[1], p[2])))
        .and_then(|b| b.expanded(grow))
        .and_then(|b| b.intersect(stored));
    Ok(tight.unwrap_or(stored))
}

/// The points of a face's vertices.
fn face_points(body: &Brep, f: FaceId) -> Result<Vec<Point3>, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let mut out = Vec::new();
    for u in face.uses() {
        let e = u.record().edge;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        for v in edge.ends() {
            out.push(body.vertex(v).ok_or_else(|| absent(v.into()))?.point());
        }
    }
    Ok(out)
}

/// The eight corners of a box.
fn box_corners(b: &Extent3d) -> Vec<Point3> {
    let mut v = Vec::with_capacity(8);
    for i in [b.x_min(), b.x_max()] {
        for j in [b.y_min(), b.y_max()] {
            for k in [b.z_min(), b.z_max()] {
                v.push(Point3::new(i, j, k));
            }
        }
    }
    v
}

/// The neighbours' uses of gap edges, by neighbour, loop and position.
fn bounds(work: &Work<'_, '_>, gone: &BTreeSet<FaceId>) -> Result<Vec<Bound>, LocalError> {
    let body = work.body;
    let mut neighbours = BTreeSet::new();
    for &g in gone {
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        for u in face.uses() {
            let e = u.record().edge;
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            // A pole (a collapsed edge only the gone faces use) goes with them.
            if matches!(edge.shape(), EdgeShape::Collapsed)
                && edge.fins().all(|f| gone.contains(&f.face))
            {
                continue;
            }
            if edge.fins().count() != 2 {
                return Err(DeleteUnsupported::NonManifold { edge: e }.into());
            }
            neighbours.extend(edge.fins().map(|f| f.face).filter(|f| !gone.contains(f)));
        }
    }
    let mut out = Vec::new();
    for &n in &neighbours {
        let face = body.face(n).ok_or_else(|| absent(n.into()))?;
        let flip = out_reversed(body, n)?;
        for (lp, l) in face.record().loops.iter().enumerate() {
            for (pos, u) in l.uses.iter().enumerate() {
                let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                if edge.fins().any(|f| gone.contains(&f.face)) {
                    let geom = edge.geometry();
                    let sense = if flip { u.sense.reversed() } else { u.sense };
                    out.push(Bound {
                        face: n,
                        lp,
                        pos,
                        sense,
                        from: geom.start(sense),
                        to: geom.end(sense),
                    });
                }
            }
        }
    }
    Ok(out)
}

/// The bounds chained end to start into closed cycles, each from its lowest bound.
fn cycles(bounds: &[Bound]) -> Result<Vec<Vec<Bound>>, LocalError> {
    let mut by_from: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, b) in bounds.iter().enumerate() {
        if by_from.insert(b.from, i).is_some() {
            return Err(DeleteUnsupported::Pinched { vertex: b.from }.into());
        }
    }
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for start in 0..bounds.len() {
        if seen.contains(&start) {
            continue;
        }
        let mut c = Vec::new();
        let mut i = start;
        loop {
            let b = *nth(bounds, i)?;
            if !seen.insert(i) {
                if i == start {
                    break;
                }
                return Err(DeleteUnsupported::Pinched { vertex: b.from }.into());
            }
            c.push(b);
            let to = b.to;
            i = *by_from
                .get(&to)
                .ok_or(DeleteUnsupported::Pinched { vertex: to })?;
        }
        out.push(c);
    }
    Ok(out)
}

/// The deleted faces in pieces joined by shared edges, each face's piece number (pieces by
/// their lowest face).
fn pieces(body: &Brep, gone: &BTreeSet<FaceId>) -> Result<BTreeMap<FaceId, usize>, LocalError> {
    let mut piece: BTreeMap<FaceId, usize> = BTreeMap::new();
    let mut next = 0;
    for &start in gone {
        if piece.contains_key(&start) {
            continue;
        }
        let mut stack = vec![start];
        piece.insert(start, next);
        while let Some(f) = stack.pop() {
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            for u in face.uses() {
                let e = u.record().edge;
                let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
                for fin in edge.fins() {
                    if gone.contains(&fin.face) && !piece.contains_key(&fin.face) {
                        piece.insert(fin.face, next);
                        stack.push(fin.face);
                    }
                }
            }
        }
        next += 1;
    }
    Ok(piece)
}

/// The deleted face on the other side of a bound's edge.
fn gap_face(body: &Brep, gone: &BTreeSet<FaceId>, b: Bound) -> Result<FaceId, LocalError> {
    let face = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
    let u = face
        .record()
        .loops
        .get(b.lp)
        .and_then(|l| l.uses.get(b.pos))
        .ok_or(LocalDefect::Boundary)?;
    let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
    edge.fins()
        .map(|f| f.face)
        .find(|f| gone.contains(f))
        .ok_or_else(|| LocalDefect::Boundary.into())
}

/// What a closure adds: one box over all of it, or a band's pieces (LO14), each taken with
/// the deleted faces' boxes it meets.
struct Reach {
    parts: Vec<Extent3d>,
    split: bool,
    /// The middle of a shaft nothing the closure adds or takes off reaches.
    core: Option<mouths::Core>,
}

impl Reach {
    fn whole(b: Extent3d) -> Self {
        Self {
            parts: vec![b],
            split: false,
            core: None,
        }
    }
}

/// A planar cap (the pin's `planar_cap_rebuild`, `blend/feature_executive.rs`): each cycle
/// lies in a plane, shown on its edges' control hulls within the intersection tolerance
/// ([`scx_curve::plane_of`], the pin's own planarity proof), else
/// [`DeleteRefusal::LoopNotPlanar`].
///
/// A cycle that is a whole loop of a plane neighbour lies in that neighbour's plane (its
/// edges are the neighbour's): [`close`] drops it, as it drops any such loop (an outer loop
/// is refused there). The pin makes that cap a face of its own beside the neighbour (one
/// plane in two faces); scx's loop drop gives the neighbour the capped ground.
///
/// Any other cycle is capped by a new plane face on its gap edges, as the pin's
/// (`CreatePlanarFaceWith3DCurves`): the edges stay, each used the way the deleted face
/// used it, and the cap takes the deleted face's shells, the way out in front. The plane's
/// normal is set to the way out once the loop's pcurves show its sense ([`apply`]).
fn capped(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Reach, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut own = Vec::new();
    let mut caps = Vec::new();
    let mut cover: Option<Extent3d> = None;
    for c in cycles {
        let mut pieces = Vec::with_capacity(c.len());
        let mut uses = Vec::with_capacity(c.len());
        for b in c {
            let u = bound_use(body, b)?;
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            if let EdgeShape::Curve {
                curve, interval, ..
            } = &edge.geometry().shape
            {
                pieces.push((curve, *interval));
            }
            // The bound reads the neighbour's use the way out; the cap's runs the other way.
            uses.push((u.edge, u.sense.reversed()));
        }
        let plane = match scx_curve::plane_of::plane_of(&pieces, work.tol) {
            Ok(Some(p)) => p,
            Ok(None) => {
                return Err(DeleteRefusal::LoopNotPlanar {
                    faces: faces.to_vec(),
                }
                .into());
            }
            Err(PlaneError::NoHull { .. } | PlaneError::Overflow) => {
                return Err(DeleteUnsupported::PlanarCap {
                    faces: faces.to_vec(),
                }
                .into());
            }
            Err(_) => return Err(LocalDefect::Boundary.into()),
        };
        let first = *nth(c, 0)?;
        let face = body
            .face(first.face)
            .ok_or_else(|| absent(first.face.into()))?;
        let whole = face
            .record()
            .loops
            .get(first.lp)
            .is_some_and(|l| l.uses.len() == c.len())
            && c.iter().all(|x| x.face == first.face && x.lp == first.lp);
        if whole && matches!(face.surface(), Surface::Plane(_)) {
            own.push(c.clone());
            continue;
        }
        uses.reverse();
        for (curve, interval) in &pieces {
            let b = enclose(curve, interval.min(), interval.max())?;
            cover = Some(cover.map_or(b, |x| x.union(b)));
        }
        let of = gap_face(body, &gone, first)?;
        let sides = body
            .face(of)
            .ok_or_else(|| absent(of.into()))?
            .record()
            .sides;
        let sides = if out_reversed(body, of)? {
            [sides[1], sides[0]]
        } else {
            sides
        };
        let normal = plane.normal.as_vec();
        let [_, across, _] = normal
            .make_unit_ortho_vectors(None)
            .map_err(|_| LocalDefect::Boundary)?;
        let frame =
            Frame::new(plane.origin, normal, across.as_vec()).ok_or(LocalDefect::Boundary)?;
        caps.push(Cap {
            frame,
            sides,
            uses,
            of,
        });
    }
    let Some(mut cover) = cover else {
        return close(work, faces, cycles, given, plan);
    };
    if !own.is_empty() {
        for p in close(work, faces, &own, given, plan)?.parts {
            cover = cover.union(p);
        }
    }
    plan.caps.extend(caps);
    Ok(Reach::whole(cover))
}

/// Plans the closure of one piece into `plan`; returns what it adds.
fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    (reach, strict): (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Reach, LocalError> {
    let body = work.body;
    let whole = |c: &[Bound]| -> bool {
        let Some(b) = c.first() else { return false };
        let len = body
            .face(b.face)
            .and_then(|f| f.record().loops.get(b.lp).map(|l| l.uses.len()));
        c.iter().all(|x| x.face == b.face && x.lp == b.lp) && len == Some(c.len())
    };
    if cycles.iter().all(|c| whole(c)) {
        let mut patch: Option<Extent3d> = None;
        for (i, c) in cycles.iter().enumerate() {
            let b = *nth(c, 0)?;
            let rec = body
                .face(b.face)
                .ok_or_else(|| absent(b.face.into()))?
                .record();
            let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
            let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
            match alone.is_bounded_region() {
                Some(false) => {}
                Some(true) => {
                    // Every cycle an outer loop (each a plane's, [`rebuild`]): new loops for all.
                    if i == 0
                        && let Some(cover) = rebuild::close(work, faces, cycles, plan)?
                    {
                        return Ok(Reach::whole(cover));
                    }
                    return Err(DeleteRefusal::GapDoesNotClose {
                        faces: faces.to_vec(),
                        why: NoClosure::OuterBoundary,
                    }
                    .into());
                }
                None => return Err(DeleteUnsupported::LoopSense { face: b.face }.into()),
            }
            if !plan.drops.entry(b.face).or_default().insert(b.lp) {
                return Err(DeleteUnsupported::Interacting {
                    face: *nth(faces, 0)?,
                }
                .into());
            }
            let cover = loop_cover(&rec.surface, lp)?;
            patch = Some(patch.map_or(cover, |p| p.union(cover)));
        }
        return patch
            .map(Reach::whole)
            .ok_or_else(|| LocalDefect::Boundary.into());
    }
    if let [c0, c1] = cycles
        && let ([b0], [b1]) = (&c0[..], &c1[..])
        && b0.face != b1.face
    {
        let measure = ring_reach(work, faces, [*b0, *b1], reach)?;
        return ring(work, faces, [*b0, *b1], [&[], &[]], measure, plan).map(Reach::whole);
    }
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut rails = [None, None];
    if let [c0, c1] = cycles {
        if let Some(chain) = chain_of(body, &gone, [c0, c1])? {
            let measure = ring_reach(
                work,
                faces,
                [*nth(&chain.rails[0], 0)?, *nth(&chain.rails[1], 0)?],
                reach,
            )?;
            return ring_chain(work, faces, &chain, measure, plan).map(Reach::whole);
        }
        // A ring whose rails are cut by vertices nothing else meets (#22985: a slanted rim's
        // round, its seam apart from the cylinder's): each rail closes as one edge.
        rails = [rail_of(body, &gone, c0)?, rail_of(body, &gone, c1)?];
        if let [Some((b0, r0)), Some((b1, r1))] = &rails
            && b0.face != b1.face
        {
            let measure = ring_reach(work, faces, [*b0, *b1], reach)?;
            return ring(work, faces, [*b0, *b1], [r0, r1], measure, plan).map(Reach::whole);
        }
    }
    if let Some(r) = mouths::ring(work, faces, cycles, &rails, reach, plan)? {
        return Ok(r);
    }
    let [c] = cycles else {
        let mixed = DeleteUnsupported::MixedLoops {
            faces: faces.to_vec(),
        };
        return banded(work, faces, cycles, reach, plan, mixed.into());
    };
    if let Some(patch) = round_ends(work, faces, c, reach, plan)? {
        return Ok(Reach::whole(patch));
    }
    // The cap rim's face grows over a footprint inside its own outer loop: the pin extends no
    // surface there, so it checks no reach (any reach is enough).
    if let Some(patch) = cap_rim(work, faces, c, plan)? {
        return Ok(Reach::whole(patch));
    }
    match collapse(work, faces, c, (reach, strict), plan) {
        Err(LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::NeighbourCount {
            faces: f,
            count,
        }))) if count >= 5 => {
            let e = DeleteUnsupported::NeighbourCount { faces: f, count };
            banded(work, faces, cycles, reach, plan, e.into())
        }
        r => r.map(Reach::whole),
    }
}

/// A cap whose rim is a closed run of one loop of one face, not the whole loop (the pin's
/// #23121, `remove_cap_rims`: a boss on a face whose footprint touches the face's rim at a
/// vertex): the run is taken out of the loop, which closes through that vertex, and the face
/// runs on across the footprint as it does over a dropped inner loop. The face is a plane and
/// the run, read as a loop of its own, bounds a hole of it, as a dropped loop must. `None`
/// when the cycle is not such a run (the other closures then try it).
fn cap_rim(
    work: &Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let Some(b) = c.first() else { return Ok(None) };
    if c.iter().any(|x| x.face != b.face || x.lp != b.lp) {
        return Ok(None);
    }
    let rec = body
        .face(b.face)
        .ok_or_else(|| absent(b.face.into()))?
        .record();
    if !matches!(rec.surface, Surface::Plane(_)) {
        return Ok(None);
    }
    let lp = rec.loops.get(b.lp).ok_or(LocalDefect::Boundary)?;
    let n = lp.uses.len();
    let out: BTreeSet<usize> = c.iter().map(|x| x.pos).collect();
    if out.len() != c.len() || out.len() >= n {
        return Ok(None);
    }
    // One run round the loop: exactly one kept use is followed by a taken one.
    let starts = (0..n)
        .filter(|&i| !out.contains(&i) && out.contains(&((i + 1) % n)))
        .count();
    if starts != 1 {
        return Ok(None);
    }
    let run: Vec<EdgeUse> = (0..n)
        .filter(|i| out.contains(i))
        .filter_map(|i| lp.uses.get(i).cloned())
        .collect();
    let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![LoopRecord::new(run)]);
    if alone.is_bounded_region() != Some(false) {
        return Ok(None);
    }
    let cover = loop_cover(
        &rec.surface,
        alone.loops.first().ok_or(LocalDefect::Boundary)?,
    )?;
    let edit = plan.edits.entry((b.face, b.lp)).or_default();
    if !edit.out.is_disjoint(&out) || !edit.new.is_empty() {
        return Err(DeleteUnsupported::Interacting {
            face: *nth(faces, 0)?,
        }
        .into());
    }
    edit.out.extend(out);
    plan.touched.insert(b.face);
    // The faces through the vertex the run closes at touch the footprint there alone: the
    // footprint is the cap's base, under its material, so no face of the body crosses it.
    let ran: BTreeSet<VertexId> = c.iter().flat_map(|x| [x.from, x.to]).collect();
    let mut junction: BTreeSet<VertexId> = BTreeSet::new();
    for (i, u) in lp.uses.iter().enumerate() {
        if edit_out_has(plan, b.face, b.lp, i) {
            continue;
        }
        let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        for v in [e.start().id(), e.end().id()] {
            if ran.contains(&v) {
                junction.insert(v);
            }
        }
    }
    for f in body.faces() {
        let at = |u: scx_brep::Use<'_>| {
            let e = u.edge();
            junction.contains(&e.start().id()) || junction.contains(&e.end().id())
        };
        if f.id() != b.face && !faces.contains(&f.id()) && f.uses().any(at) {
            plan.ridges.insert(f.id());
        }
    }
    Ok(Some(cover))
}

/// Whether the plan takes use `pos` out of loop `lp` of `face`.
fn edit_out_has(plan: &Plan, face: FaceId, lp: usize, pos: usize) -> bool {
    plan.edits
        .get(&(face, lp))
        .is_some_and(|e| e.out.contains(&pos))
}

/// A ring's supports, each with its rim's vertex, against the reach given (`PT39`), as the
/// pin's annular closure checks coaxial cylinders and cones: `None` where that decides it,
/// else the reach for the ring's closure to measure its supports' growth against
/// ([`ring_grown`]).
fn ring_reach<'r>(
    work: &Work<'_, '_>,
    faces: &[FaceId],
    b: [Bound; 2],
    reach: &'r BTreeMap<FaceId, Length>,
) -> Result<Option<&'r BTreeMap<FaceId, Length>>, LocalError> {
    if !b.iter().any(|x| reach.contains_key(&x.face)) {
        return Ok(None);
    }
    let shared = one_surface(work, b[0].face, b[1].face)?;
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(work.body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let annular = crate::reach::ring(
        [
            (b[0].face, work.surface_of(b[0].face)?, point(b[0].from)?),
            (b[1].face, work.surface_of(b[1].face)?, point(b[1].from)?),
        ],
        shared,
        faces,
        reach,
        work.tol,
    )?;
    Ok((!annular).then_some(reach))
}

/// A ring's supports' growth against `reach` (`PT39`; the pin extends each by it,
/// `ext_surface_rebuild`): each support from its rails to the new closed `curve` over
/// `ivl`, and over the added parts of the spokes it holds ([`grown_reach`]).
fn ring_grown(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    rails: [&[Bound]; 2],
    (curve, ivl): (&Curve, Extent1d),
    extended: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    reach: &BTreeMap<FaceId, Length>,
) -> Result<(), LocalError> {
    let body = work.body;
    let mut each = Vec::with_capacity(2);
    for r in rails {
        let face = nth(r, 0)?.face;
        let mut pieces = vec![(curve.clone(), ivl.min(), ivl.max())];
        for (e, (c, i)) in extended {
            if !work.fins(*e)?.contains(&face) {
                continue;
            }
            let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
            let EdgeShape::Curve { interval: old, .. } = edge.shape() else {
                return Err(absent((*e).into()));
            };
            for (lo, hi, _) in growth(work, c, *i, *old)? {
                pieces.push((c.clone(), lo, hi));
            }
        }
        each.push((face, bound_curves(body, r)?, pieces));
    }
    grown_reach(work, faces, &each, reach)
}

/// A band's closure (LO14) where `band` finds one, else `old`: the cause the gap had before.
/// A refusal on the way (a meet that runs backwards) keeps `old`, since the band is only one
/// way such a gap might close; a band found but grown beyond the reach is that refusal.
fn banded(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
    old: LocalError,
) -> Result<Reach, LocalError> {
    match band(work, faces, cycles, reach, plan) {
        Ok(Some(parts)) => Ok(Reach {
            parts,
            split: true,
            core: None,
        }),
        Err(
            e @ LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
                ..
            })),
        ) => Err(e),
        Ok(None) | Err(LocalError::Refused(_)) => Err(old),
        Err(e) => Err(e),
    }
}

/// Plans a ring's closure (research 78 LO6): two cycles of one closed edge each, on two
/// neighbours, close to one closed edge where the neighbours meet. Each cycle's vertex moves
/// to the new edge, carrying at most one spoke with it, and merges with the other's. Where
/// `reach` is given, the supports' growth is measured against it ([`ring_grown`]).
fn ring(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    b: [Bound; 2],
    rest: [&[Bound]; 2],
    reach: Option<&BTreeMap<FaceId, Length>>,
    plan: &mut Plan,
) -> Result<Extent3d, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let mut rails = Vec::with_capacity(2);
    for x in b {
        let s = body
            .face(x.face)
            .ok_or_else(|| absent(x.face.into()))?
            .surface();
        // A NURBS side is continued past its domain, as the pin's ring removal grows its
        // tangent faces ("Continued neighbours"); a procedural one is refused.
        if matches!(s, Surface::Nurbs(_)) {
            continue_nurbs(work, x.face)?;
        } else if !is_analytic(s) {
            return Err(DeleteUnsupported::Surface { face: x.face }.into());
        }
        rails.push(bound_use(body, &x)?);
    }
    // The spokes: edges off the gap at either cycle's vertex, at most one each.
    let mut spokes: Vec<(EdgeId, Curve, VertexId, usize)> = Vec::new();
    for (i, x) in b.iter().enumerate() {
        let vx = body.vertex(x.from).ok_or_else(|| absent(x.from.into()))?;
        let off: Vec<EdgeId> = vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .map(scx_brep::Edge::id)
            .collect();
        match off[..] {
            [] => {}
            [s] => {
                let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
                let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
                    return Err(DeleteUnsupported::Junction { vertex: x.from }.into());
                };
                if spokes.iter().any(|q| q.0 == s) || !shared_ok(body, plan, s, x.from)? {
                    return Err(DeleteUnsupported::Junction { vertex: x.from }.into());
                }
                spokes.push((s, curve.clone(), x.from, i));
            }
            _ => return Err(DeleteUnsupported::Junction { vertex: x.from }.into()),
        }
    }
    let corners = work.work_box(&BTreeSet::new())?;
    let gap = nth(&rails, 0)?.edge;
    let pieces = match work.section(gap, b[0].face, b[1].face, &corners)? {
        NewCurve::Pieces(pieces, _) => pieces,
        NewCurve::Coincident if rest.iter().all(|r| r.is_empty()) => {
            return ring_fuse(work, b, &rails, &spokes, plan)?.ok_or_else(refuse);
        }
        _ => return Err(refuse()),
    };
    let old = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let (p0, p1) = (old(b[0].from)?, old(b[1].from)?);
    let mid = Point3::new(
        0.5 * (p0.x + p1.x),
        0.5 * (p0.y + p1.y),
        0.5 * (p0.z + p1.z),
    );
    if pieces.iter().any(|pc| pc.contact == Contact::Tangent) {
        return Err(DeleteUnsupported::TangentMeet { edge: gap }.into());
    }
    // The closed meet: a closed form's periodic piece nearest the rails, else (a NURBS side,
    // or an analytic pair with no closed form) the traced pieces joined into the closed curve
    // (as a mouth's, [`mouths::closed_from`]) from the foot of the first cycle's vertex on
    // the nearest piece.
    let traced = closed_near(&pieces, mid)?.is_none();
    let first = if traced {
        let mut near: Option<(f64, Point3)> = None;
        for pc in &pieces {
            let inv = work.foot_on(&pc.curve, p0)?;
            let f = inv.foot();
            if near.is_none_or(|(d, _)| f.distance < d) {
                near = Some((f.distance, pc.curve.point(f.at)));
            }
        }
        let (_, q) = near.ok_or_else(refuse)?;
        mouths::closed_from(work, &pieces, q)?.ok_or_else(refuse)?
    } else {
        closed_near(&pieces, mid)?.ok_or_else(refuse)?.curve.clone()
    };
    // The new vertex: where a spoke reaches the other neighbour, else the foot of the first
    // cycle's vertex on the new edge.
    let p = match spokes.first() {
        Some((_, c, v, i)) => {
            let far = work.surface_of(nth(&b, 1 - i)?.face)?.clone();
            let Some(p) = work.hit(c, &far, old(*v)?, &corners)? else {
                return Err(refuse());
            };
            p
        }
        None => first.point(work.foot_on(&first, p0)?.foot().at),
    };
    if work.foot_on(&first, p)?.foot().distance > work.tol {
        return Err(refuse());
    }
    let keep = b[0].from.min(b[1].from);
    let moved: BTreeMap<VertexId, Point3> = b.iter().map(|x| (x.from, p)).collect();
    let pairs: Vec<(EdgeId, Curve)> = spokes.iter().map(|q| (q.0, q.1.clone())).collect();
    let prior = placed(plan);
    let Some(extended) = extend(work, &pairs, &moved, &prior)? else {
        return Err(refuse());
    };
    // The new closed edge from `p`, run the way the first cycle's rail ran: a periodic curve
    // over the turn from `p`, a traced one rejoined to start at `p`.
    let (curve, ivl) = if traced {
        let curve = mouths::closed_from(work, &pieces, p)?.ok_or_else(refuse)?;
        let Curve::Nurbs(n) = &curve else {
            return Err(refuse());
        };
        let ivl = n.domain();
        (curve, ivl)
    } else {
        let t0 = first.invert(p, None)?.foot().at;
        let period = first.domain().period().ok_or_else(refuse)?;
        (first, Extent1d::new(t0, t0 + period).ok_or_else(refuse)?)
    };
    let mut senses = Vec::with_capacity(2);
    for (k, u) in rails.iter().enumerate() {
        let from = *nth(&[p0, p1], k)?;
        let t = work.foot_on(&curve, from)?.foot().at;
        senses.push(rail_sense(body, u, t, &curve)?);
    }
    let [s0, s1] = senses[..] else {
        return Err(LocalDefect::Boundary.into());
    };
    // The new edge's two uses, read the way out (as the rails), run opposite ways (CO28: a
    // countersink's top plane and its bore, whose natural normals point out of and into the
    // material, take them alike in their loops); neighbours on other shells are refused.
    let sides = |x: &Bound| -> Result<[ShellId; 2], LocalError> {
        Ok(body
            .face(x.face)
            .ok_or_else(|| absent(x.face.into()))?
            .record()
            .sides)
    };
    let (f0, f1) = (sides(&b[0])?, sides(&b[1])?);
    if (f0 != f1 && f0 != [f1[1], f1[0]]) || s0 == s1 {
        return Err(refuse());
    }
    if let Some(reach) = reach {
        let mut rails: [Vec<Bound>; 2] = [vec![b[0]], vec![b[1]]];
        for (all, r) in rails.iter_mut().zip(rest) {
            all.extend_from_slice(r);
        }
        let [r0, r1] = &rails;
        ring_grown(work, faces, [r0, r1], (&curve, ivl), &extended, reach)?;
    }
    let mut patch = enclose(&curve, ivl.min(), ivl.max())?;
    for (e, (c, i)) in extended {
        if let Some(grown) = spoke_growth(body, e, &c, i)? {
            patch = patch.union(grown);
        }
        plan.spokes.insert(e, (c, i));
    }
    for x in b.iter().chain(rest.iter().copied().flatten()) {
        if x.from != keep {
            plan.merges.insert(x.from, keep);
        }
    }
    plan.points.insert(keep, p);
    let idx = plan.edges.len();
    plan.edges.push((curve, ivl, [keep, keep]));
    for ((x, r), sense) in b.iter().zip(rest).zip([s0, s1]) {
        plan.touched.insert(x.face);
        if let Some(w) = work.wide.get(&x.face) {
            plan.wide.insert(x.face, w.clone());
        }
        let ed = plan.edits.entry((x.face, x.lp)).or_default();
        ed.out.insert(x.pos);
        ed.out.extend(r.iter().map(|y| y.pos));
        ed.new
            .entry(x.pos)
            .or_default()
            .push((Ins::New(idx), sense));
    }
    Ok(patch)
}

/// The piece within its reach of every point of `on`, each given with that reach.
fn piece_through<'p>(
    work: &mut Work<'_, '_>,
    pieces: &'p [scx_ssi::analytic::IntersectionCurve],
    on: &[(Point3, f64)],
) -> Option<&'p scx_ssi::analytic::IntersectionCurve> {
    pieces.iter().find(|pc| {
        on.iter().all(|&(p, reach)| {
            work.foot_on(&pc.curve, p)
                .is_ok_and(|i| i.foot().distance <= reach)
        })
    })
}

/// The arc of a closed curve that two edges on it leave open ([`open_arc`]).
struct OpenArc<'a> {
    curve: &'a Curve,
    ivl: Extent1d,
    /// It runs from the second edge to the first.
    flip: bool,
    /// What its high end is past the start of the edge it runs into: whole periods.
    turns: f64,
}

/// The arc of a closed curve between two edges on it, each given with its end at the gap:
/// from where the one that stops there (its interval's high end) stops to where the other
/// starts. `None` when the two are not on one closed curve or do not both leave the gap.
fn open_arc(
    body: &Brep,
    a: (EdgeId, VertexId),
    b: (EdgeId, VertexId),
) -> Result<Option<OpenArc<'_>>, LocalError> {
    let read =
        |(e, v): (EdgeId, VertexId)| -> Result<Option<(&Curve, Extent1d, bool)>, LocalError> {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                return Ok(None);
            };
            Ok(match edge.geometry().ends {
                [s, t] if s == t => None,
                [_, t] if t == v => Some((curve, *interval, true)),
                [s, _] if s == v => Some((curve, *interval, false)),
                _ => None,
            })
        };
    let (Some((ca, ia, a_stops)), Some((cb, ib, b_stops))) = (read(a)?, read(b)?) else {
        return Ok(None);
    };
    let Some(per) = ca.domain().period() else {
        return Ok(None);
    };
    if ca != cb || a_stops == b_stops {
        return Ok(None);
    }
    let (stop, start) = if a_stops {
        (ia.max(), ib.min())
    } else {
        (ib.max(), ia.min())
    };
    let end = within(ca, stop, start);
    Ok(Extent1d::new(stop, end)
        .filter(|_| end > stop && end < stop + per)
        .map(|ivl| OpenArc {
            curve: ca,
            ivl,
            flip: !a_stops,
            turns: end - start,
        }))
}

/// The closed piece nearest `at`.
fn closed_near(
    pieces: &[scx_ssi::analytic::IntersectionCurve],
    at: Point3,
) -> Result<Option<&scx_ssi::analytic::IntersectionCurve>, LocalError> {
    let mut best: Option<(f64, &scx_ssi::analytic::IntersectionCurve)> = None;
    for pc in pieces {
        if pc.curve.domain().period().is_none() {
            continue;
        }
        let d = pc.curve.invert(at, None)?.foot().distance;
        if best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, pc));
        }
    }
    Ok(best.map(|(_, pc)| pc))
}

/// The way the rail's use `u`, which starts over the parameter `at` of the closed `curve`
/// (the foot of its start there), runs along it.
fn rail_sense(body: &Brep, u: &EdgeUse, at: f64, curve: &Curve) -> Result<Sense, LocalError> {
    let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
    let EdgeShape::Curve {
        curve: rc,
        interval,
    } = &edge.geometry().shape
    else {
        return Err(LocalDefect::Boundary.into());
    };
    // The rail's vertex is where its use starts: no inversion (a rail on a round may be a
    // spline, #22985).
    let t = if u.sense == Sense::Forward {
        interval.min()
    } else {
        interval.max()
    };
    let d = rc.jet::<1>(t, Approach::Above).d[0];
    let d = if u.sense == Sense::Forward { d } else { -d };
    // The new curve's direction where the rail's vertex stands over it, not at the new
    // vertex: a ring's two vertices may sit at different turns of it (CO28: a countersink's
    // rim vertex and its bore's seam).
    let along = curve.jet::<1>(at, Approach::Above).d[0];
    Ok(if d.dot(along) >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    })
}

/// The box of what spoke `e` gains as it becomes `i` of `c`, read in the old interval's
/// period: a periodic spoke (a sphere's meridian) may come back a whole period on, which
/// compared as is would take in nearly the whole circle and meet faces the closure never
/// reaches. `None` when it gains nothing.
fn spoke_growth(
    body: &Brep,
    e: EdgeId,
    c: &Curve,
    i: Extent1d,
) -> Result<Option<Extent3d>, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { interval: was, .. } = &edge.geometry().shape else {
        return Err(absent(e.into()));
    };
    let shift = c
        .domain()
        .period()
        .map_or(0.0, |per| ((was.mid() - i.mid()) / per).round() * per);
    let (lo, hi) = (i.min() + shift, i.max() + shift);
    let mut out: Option<Extent3d> = None;
    if lo < was.min() {
        out = Some(enclose(c, lo, was.min())?);
    }
    if hi > was.max() {
        let b = enclose(c, was.max(), hi)?;
        out = Some(out.map_or(b, |o| o.union(b)));
    }
    Ok(out)
}

/// A ring's rail cut into several edges (#22985): the cycle `c` on one neighbour's loop,
/// every vertex but at most one met by nothing off the gap. The bound from that one vertex
/// (else the first) and the rest, which go with it as the rail closes to one edge; `None`
/// for any other cycle.
fn rail_of(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    c: &[Bound],
) -> Result<Option<(Bound, Vec<Bound>)>, LocalError> {
    let Some(&first) = c.first() else {
        return Ok(None);
    };
    if c.iter().any(|x| x.face != first.face || x.lp != first.lp) {
        return Ok(None);
    }
    let mut met = None;
    for (i, x) in c.iter().enumerate() {
        let vx = body.vertex(x.from).ok_or_else(|| absent(x.from.into()))?;
        if vx
            .edges()
            .any(|e| !e.fins().any(|f| gone.contains(&f.face)))
        {
            if met.is_some() {
                return Ok(None);
            }
            met = Some(i);
        }
    }
    let at = met.unwrap_or(0);
    let mut rest = c.to_vec();
    let chosen = rest.remove(at);
    Ok(Some((chosen, rest)))
}

/// A ring round split by seams into several faces (`CO34b`): its two rails, each cut into the
/// same number `n >= 2` of edges, and the round's cross edges pairing their vertices.
struct Chain {
    /// The two cycles, each all on one loop of one neighbour.
    rails: [Vec<Bound>; 2],
    /// The junctions: a vertex of each rail, joined by one cross edge of the round.
    joins: Vec<[VertexId; 2]>,
}

/// The chain of a two-cycle piece, if it is one: each cycle on one loop of one neighbour
/// (two neighbours), both with `n >= 2` uses, and every cycle vertex on exactly one edge of
/// the deleted faces alone (the cross edge between two of the round's faces, or a face's
/// seam), which runs to a vertex of the other cycle, one to one. `None` for any other shape.
fn chain_of(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    c: [&Vec<Bound>; 2],
) -> Result<Option<Chain>, LocalError> {
    let on_one = |c: &[Bound]| {
        c.first()
            .filter(|b| c.iter().all(|x| x.face == b.face && x.lp == b.lp))
            .map(|b| b.face)
    };
    let (Some(fa), Some(fb)) = (on_one(c[0]), on_one(c[1])) else {
        return Ok(None);
    };
    if fa == fb || c[0].len() < 2 || c[0].len() != c[1].len() {
        return Ok(None);
    }
    // The one cross edge at `v`, and the vertex it runs to.
    let cross = |v: VertexId| -> Result<Option<VertexId>, LocalError> {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mut on = vx
            .edges()
            .filter(|e| e.fins().all(|f| gone.contains(&f.face)));
        let (Some(e), None) = (on.next(), on.next()) else {
            return Ok(None);
        };
        let [s, t] = e.geometry().ends;
        let w = if s == v { t } else { s };
        Ok((w != v).then_some(w))
    };
    let other: BTreeSet<VertexId> = c[1].iter().map(|b| b.from).collect();
    let mut met = BTreeSet::new();
    let mut joins = Vec::with_capacity(c[0].len());
    for b in c[0] {
        let Some(w) = cross(b.from)? else {
            return Ok(None);
        };
        if !other.contains(&w) || cross(w)? != Some(b.from) || !met.insert(w) {
            return Ok(None);
        }
        joins.push([b.from, w]);
    }
    Ok(Some(Chain {
        rails: [c[0].clone(), c[1].clone()],
        joins,
    }))
}

/// Plans a split ring's closure (`CO34b`): as [`ring`], the two neighbours close to their
/// section's closed piece nearest the gap, but cut at the chain's `n` junctions into `n` new
/// edges. Each junction's two vertices merge on the section where a spoke at either reaches
/// the other neighbour (the first such spoke; any other runs on to the same point), else at
/// the foot of their midpoint; each rail is replaced by the new edge between its ends'
/// junctions that holds its middle's foot. The pin's chain removal
/// (`blend/fillet_removal/chain.rs`, after SMLib) meets the sharp curve with each cross
/// edge's plane instead; the spoke's hit is the point the seam must reach anyway.
fn ring_chain(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    chain: &Chain,
    reach: Option<&BTreeMap<FaceId, Length>>,
    plan: &mut Plan,
) -> Result<Extent3d, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let b0 = *nth(&chain.rails[0], 0)?;
    let side = [b0.face, nth(&chain.rails[1], 0)?.face];
    for f in side {
        if !is_analytic(work.surface_of(f)?) {
            return Err(DeleteUnsupported::Surface { face: f }.into());
        }
    }
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let mid = |j: &[VertexId; 2]| -> Result<Point3, LocalError> {
        let (p, q) = (point(j[0])?, point(j[1])?);
        Ok(Point3::new(
            0.5 * (p.x + q.x),
            0.5 * (p.y + q.y),
            0.5 * (p.z + q.z),
        ))
    };
    // The spokes: edges off the gap at a junction's vertices, at most one each.
    let mut spokes: Vec<(EdgeId, Curve, VertexId, usize)> = Vec::new();
    for j in &chain.joins {
        for (i, &v) in j.iter().enumerate() {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let off: Vec<EdgeId> = vx
                .edges()
                .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
                .map(scx_brep::Edge::id)
                .collect();
            match off[..] {
                [] => {}
                [s] => {
                    let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
                    let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
                        return Err(DeleteUnsupported::Junction { vertex: v }.into());
                    };
                    if spokes.iter().any(|q| q.0 == s) || !shared_ok(body, plan, s, v)? {
                        return Err(DeleteUnsupported::Junction { vertex: v }.into());
                    }
                    spokes.push((s, curve.clone(), v, i));
                }
                _ => return Err(DeleteUnsupported::Junction { vertex: v }.into()),
            }
        }
    }
    let corners = work.work_box(&BTreeSet::new())?;
    let gap = body
        .face(b0.face)
        .and_then(|f| f.record().loops.get(b0.lp))
        .and_then(|l| l.uses.get(b0.pos))
        .map(|u| u.edge)
        .ok_or(LocalDefect::Boundary)?;
    let NewCurve::Pieces(pieces, _) = work.section(gap, side[0], side[1], &corners)? else {
        return Err(refuse());
    };
    // The closed piece nearest the first junction.
    let m0 = mid(nth(&chain.joins, 0)?)?;
    let mut best: Option<(f64, &scx_ssi::analytic::IntersectionCurve)> = None;
    for pc in &pieces {
        if pc.curve.domain().period().is_none() {
            continue;
        }
        let d = pc.curve.invert(m0, None)?.foot().distance;
        if best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, pc));
        }
    }
    let Some((_, pc)) = best else {
        return Err(refuse());
    };
    if pc.contact == Contact::Tangent {
        return Err(DeleteUnsupported::TangentMeet { edge: gap }.into());
    }
    let curve = pc.curve.clone();
    let period = curve.domain().period().ok_or_else(refuse)?;
    // Each junction's point and parameter on the new curve, and its surviving vertex.
    let mut at: Vec<(f64, usize)> = Vec::with_capacity(chain.joins.len());
    let mut moved = BTreeMap::new();
    let mut keep = Vec::with_capacity(chain.joins.len());
    let mut places = Vec::with_capacity(chain.joins.len());
    for (k, j) in chain.joins.iter().enumerate() {
        let p = match spokes.iter().find(|q| j.contains(&q.2)) {
            Some((_, c, v, i)) => {
                let far = work.surface_of(*nth(&side, 1 - i)?)?.clone();
                work.hit(c, &far, point(*v)?, &corners)?
                    .ok_or_else(refuse)?
            }
            None => curve.point(curve.invert(mid(j)?, None)?.foot().at),
        };
        let inv = curve.invert(p, None)?;
        let foot = inv.foot();
        if foot.distance > work.tol {
            return Err(refuse());
        }
        at.push((foot.at, k));
        keep.push(j[0].min(j[1]));
        places.push(p);
        moved.insert(j[0], p);
        moved.insert(j[1], p);
    }
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Junctions apart: no new edge shrinks to a point.
    let n = at.len();
    for s in 0..n {
        let (k, l) = (nth(&at, s)?.1, nth(&at, (s + 1) % n)?.1);
        if nth(&places, k)?.distance(*nth(&places, l)?) <= work.tol {
            return Err(refuse());
        }
    }
    let pairs: Vec<(EdgeId, Curve)> = spokes.iter().map(|q| (q.0, q.1.clone())).collect();
    let prior = placed(plan);
    let Some(extended) = extend(work, &pairs, &moved, &prior)? else {
        return Err(refuse());
    };
    // The new edges, arc `s` from the `s`th junction along the curve to the next.
    let arcs: Vec<Extent1d> = (0..n)
        .map(|s| {
            let t0 = nth(&at, s)?.0;
            let t1 = if s + 1 == n {
                nth(&at, 0)?.0 + period
            } else {
                nth(&at, s + 1)?.0
            };
            Extent1d::new(t0, t1).ok_or_else(refuse)
        })
        .collect::<Result<_, _>>()?;
    let junction: BTreeMap<VertexId, usize> = chain
        .joins
        .iter()
        .enumerate()
        .flat_map(|(k, j)| [(j[0], k), (j[1], k)])
        .collect();
    // Each rail's arc and sense: the arc holding its middle's foot, run from its start's
    // junction to its end's (forward) or back.
    let mut uses: Vec<[Option<Sense>; 2]> = vec![[None, None]; n];
    let mut put: Vec<(Bound, usize, Sense)> = Vec::with_capacity(2 * n);
    for (i, rails) in chain.rails.iter().enumerate() {
        for x in rails {
            let u = body
                .face(x.face)
                .and_then(|f| f.record().loops.get(x.lp))
                .and_then(|l| l.uses.get(x.pos))
                .ok_or(LocalDefect::Boundary)?;
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            let EdgeShape::Curve {
                curve: rc,
                interval,
            } = &edge.geometry().shape
            else {
                return Err(LocalDefect::Boundary.into());
            };
            let tm = curve.invert(rc.point(interval.mid()), None)?.foot().at;
            let Some(s) = arcs.iter().position(|a| {
                let rel = (tm - a.min()).rem_euclid(period);
                rel > 0.0 && rel < a.max() - a.min()
            }) else {
                return Err(refuse());
            };
            let (js, je) = (nth(&at, s)?.1, nth(&at, (s + 1) % n)?.1);
            let (jf, jt) = (
                *junction.get(&x.from).ok_or_else(refuse)?,
                *junction.get(&x.to).ok_or_else(refuse)?,
            );
            let sense = if (jf, jt) == (js, je) {
                Sense::Forward
            } else if (jf, jt) == (je, js) {
                Sense::Reversed
            } else {
                return Err(refuse());
            };
            let slot = uses
                .get_mut(s)
                .and_then(|w| w.get_mut(i))
                .ok_or(LocalDefect::Boundary)?;
            if slot.replace(sense).is_some() {
                return Err(refuse());
            }
            put.push((*x, s, sense));
        }
    }
    // Every new edge has one use on each neighbour, read the way out: opposite (as
    // [`ring`]).
    let sides = |f: FaceId| -> Result<[ShellId; 2], LocalError> {
        Ok(body.face(f).ok_or_else(|| absent(f.into()))?.record().sides)
    };
    let (f0, f1) = (sides(side[0])?, sides(side[1])?);
    if f0 != f1 && f0 != [f1[1], f1[0]] {
        return Err(refuse());
    }
    for w in &uses {
        let [Some(s0), Some(s1)] = *w else {
            return Err(refuse());
        };
        if s0 == s1 {
            return Err(refuse());
        }
    }
    let whole = Extent1d::new(nth(&at, 0)?.0, nth(&at, 0)?.0 + period).ok_or_else(refuse)?;
    if let Some(reach) = reach {
        let rails = [&chain.rails[0][..], &chain.rails[1][..]];
        ring_grown(work, faces, rails, (&curve, whole), &extended, reach)?;
    }
    let mut patch = enclose(&curve, whole.min(), whole.max())?;
    for (e, (c, i)) in extended {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { interval: was, .. } = &edge.geometry().shape else {
            return Err(absent(e.into()));
        };
        // The part added to the spoke, read in the old interval's period (as [`ring`]).
        let shift = c
            .domain()
            .period()
            .map_or(0.0, |per| ((was.mid() - i.mid()) / per).round() * per);
        let (lo, hi) = (i.min() + shift, i.max() + shift);
        if lo < was.min() {
            patch = patch.union(enclose(&c, lo, was.min())?);
        }
        if hi > was.max() {
            patch = patch.union(enclose(&c, was.max(), hi)?);
        }
        plan.spokes.insert(e, (c, i));
    }
    for (k, j) in chain.joins.iter().enumerate() {
        let kv = *nth(&keep, k)?;
        for &v in j {
            if v != kv {
                plan.merges.insert(v, kv);
            }
        }
        plan.points.insert(kv, *nth(&places, k)?);
    }
    let base = plan.edges.len();
    for (s, ivl) in arcs.iter().enumerate() {
        let (ks, ke) = (nth(&at, s)?.1, nth(&at, (s + 1) % n)?.1);
        plan.edges
            .push((curve.clone(), *ivl, [*nth(&keep, ks)?, *nth(&keep, ke)?]));
    }
    for (x, s, sense) in put {
        plan.touched.insert(x.face);
        let ed = plan.edits.entry((x.face, x.lp)).or_default();
        ed.out.insert(x.pos);
        ed.new
            .entry(x.pos)
            .or_default()
            .push((Ins::New(base + s), sense));
    }
    Ok(patch)
}

/// A ring whose two neighbours lie on one surface (exactly, [`one_surface`]; LO12): the
/// neighbours' section is the whole surface, so no edge closes it. Instead one rail is kept
/// and the other neighbour takes it in place of its own, its spoke (a seam, if the rails have
/// spokes) run on to the kept rail's vertex; the fused pair becomes one face in the heal.
/// `None` when the surfaces are not one or no side's seam runs on to the other's vertex.
fn ring_fuse(
    work: &mut Work<'_, '_>,
    b: [Bound; 2],
    rails: &[EdgeUse],
    spokes: &[(EdgeId, Curve, VertexId, usize)],
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    if !one_surface(work, b[0].face, b[1].face)? {
        return Ok(None);
    }
    let count = |i: usize| spokes.iter().filter(|q| q.3 == i).count();
    if count(0) != count(1) {
        return Err(DeleteUnsupported::Junction { vertex: b[0].from }.into());
    }
    let rail = |u: &EdgeUse| -> Result<(Curve, Extent1d), LocalError> {
        let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        match &edge.geometry().shape {
            EdgeShape::Curve { curve, interval } => Ok((curve.clone(), *interval)),
            EdgeShape::Collapsed => Err(LocalDefect::Boundary.into()),
        }
    };
    let prior = placed(plan);
    for k in 0..2 {
        let o = 1 - k;
        let (bk, bo) = (*nth(&b, k)?, *nth(&b, o)?);
        let (rk, ro) = (nth(rails, k)?, nth(rails, o)?);
        let pk = body
            .vertex(bk.from)
            .ok_or_else(|| absent(bk.from.into()))?
            .point();
        // The other side's seam runs on to the kept vertex.
        let mut extended = None;
        if let (Some(sk), Some(so)) = (
            spokes.iter().find(|q| q.3 == k),
            spokes.iter().find(|q| q.3 == o),
        ) {
            let seam =
                |s: EdgeId, f: FaceId| -> Result<bool, LocalError> { Ok(work.fins(s)? == [f, f]) };
            if !seam(sk.0, bk.face)? || !seam(so.0, bo.face)? {
                continue;
            }
            let moved = BTreeMap::from([(bo.from, pk)]);
            let Some(x) = extend(work, &[(so.0, so.1.clone())], &moved, &prior)? else {
                continue;
            };
            extended = Some((sk.0, x));
        }
        // The other side's use of the kept rail runs the way its own rail ran, and against
        // the kept side's use.
        let ((ck, _), (co, _)) = (rail(rk)?, rail(ro)?);
        let dk = ck
            .jet::<1>(ck.invert(pk, None)?.foot().at, Approach::Above)
            .d[0];
        let d = co
            .jet::<1>(co.invert(pk, None)?.foot().at, Approach::Above)
            .d[0];
        let along = dk.dot(if ro.sense == Sense::Forward { d } else { -d });
        let sense = if along > 0.0 {
            Sense::Forward
        } else if along < 0.0 {
            Sense::Reversed
        } else {
            continue;
        };
        if sense != rk.sense.reversed() {
            continue;
        }
        let (curve, ivl) = rail(rk)?;
        let mut patch = enclose(&curve, ivl.min(), ivl.max())?;
        if let Some((sk, x)) = extended {
            for (e, (c, i)) in x {
                patch = patch.union(enclose(&c, i.min(), i.max())?);
                plan.spokes.insert(e, (c, i));
            }
            plan.merges.insert(bo.from, bk.from);
            plan.open.insert(sk);
        }
        plan.kept.insert(rk.edge);
        plan.fuse.push((bk.face, bo.face));
        plan.touched.insert(bo.face);
        let ed = plan.edits.entry((bo.face, bo.lp)).or_default();
        ed.out.insert(bo.pos);
        ed.new
            .entry(bo.pos)
            .or_default()
            .push((Ins::Old(rk.edge), sense));
        return Ok(Some(patch));
    }
    Ok(None)
}

/// Whether faces `fa` and `fb` lie on one surface, decided exactly on their stored numbers:
/// one point set with the same normal everywhere (LO12). Planes: equal normals and the second
/// origin on the first plane. Cylinders: one axis line (equal or opposite directions), equal
/// radii and senses. Any other pair is not one surface, and rounding between two meant-equal
/// planes or cylinders makes them not one: the caller refuses.
///
/// Cones (CO28): one axis line and equal senses read along the first axis, exactly, and the
/// second cone's radius within the tolerance of the first's over every height either face
/// reaches, proved exactly by [`cones_within`]. A tapered profile revolved in two pieces
/// rounds its slopes and radii apart by an ulp or two, so an exact test refused every such
/// cone; the proof bounds the rounding instead, and the fused face takes the first surface,
/// which then holds the second face's edges within the tolerance over the whole span.
fn one_surface(work: &Work<'_, '_>, fa: FaceId, fb: FaceId) -> Result<bool, LocalError> {
    let face = |f: FaceId| work.body.face(f).ok_or_else(|| absent(f.into()));
    let (a, b) = (face(fa)?.surface(), face(fb)?.surface());
    Ok(match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let (f, g) = (p.frame(), q.frame());
            let (n, m) = (*f.z(), *g.z());
            n.x == m.x && n.y == m.y && n.z == m.z && dot_from(f, g.origin()).sign() == 0
        }
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            p.radius().mm() == q.radius().mm()
                && p.sense() == q.sense()
                && on_axis(p.frame(), q.frame()).is_some()
        }
        (Surface::Cone(p), Surface::Cone(q)) => {
            let Some(flip) = on_axis(p.frame(), q.frame()) else {
                return Ok(false);
            };
            let (slope, sense) = if flip {
                (-q.slope(), q.sense().reversed())
            } else {
                (q.slope(), q.sense())
            };
            if sense != p.sense() {
                return Ok(false);
            }
            // The heights both faces reach along the first axis: their boxes' corners.
            let (Some(ba), Some(bb)) = (face(fa)?.bounding_box(), face(fb)?.bounding_box()) else {
                return Ok(false);
            };
            let bx = ba.union(bb);
            let (o, z) = (p.frame().origin(), *p.frame().z());
            let (lo, hi) = (bx.min(), bx.max());
            let mut span = [f64::INFINITY, f64::NEG_INFINITY];
            for i in 0..8 {
                let c = Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                );
                let h = z.x * (c.x - o.x) + z.y * (c.y - o.y) + z.z * (c.z - o.z);
                span = [span[0].min(h), span[1].max(h)];
            }
            // Rounded heights only widen or shift the span by an ulp of the box; the margin
            // keeps it a superset.
            let m = work.tol + 1e-9 * (span[0].abs() + span[1].abs());
            cones_within(
                p,
                q.radius().mm(),
                slope,
                q.frame().origin(),
                [span[0] - m, span[1] + m],
                work.tol,
            )
        }
        _ => false,
    })
}

/// Whether the cone of radius `r` (at its origin `oq`) and slope `k` (both read along `p`'s
/// axis, on that axis line) stays within `tol` of `p`'s radius over the heights `span` of
/// `p`'s frame, exactly. The radial gap at height `v` is the line
/// `d(v) = (r - p.r - k h) + (k - p.k) v`, `h` the height of `oq`, so it is within `tol`
/// over the span when it is at both ends; each end is two exact signs. The surfaces' normal
/// distance is at most the radial gap.
fn cones_within(
    p: &scx_surface::Cone,
    r: f64,
    k: f64,
    oq: Point3,
    span: [f64; 2],
    tol: f64,
) -> bool {
    if !span.iter().all(|v| v.is_finite()) {
        return false;
    }
    let h = dot_from(p.frame(), oq);
    let base = Expansion::of(r)
        .sub(&Expansion::of(p.radius().mm()))
        .sub(&Expansion::of(k).mul(&h));
    let dk = Expansion::difference(k, p.slope());
    span.iter().all(|&v| {
        let d = base.add(&dk.mul(&Expansion::of(v)));
        d.sub(&Expansion::of(tol)).sign() <= 0 && d.add(&Expansion::of(tol)).sign() >= 0
    })
}

/// `z · (p - origin)` of the frame `f`, exactly.
fn dot_from(f: &Frame, p: Point3) -> Expansion {
    let (z, o) = (*f.z(), f.origin());
    Expansion::of(z.x)
        .mul(&Expansion::difference(p.x, o.x))
        .add(&Expansion::of(z.y).mul(&Expansion::difference(p.y, o.y)))
        .add(&Expansion::of(z.z).mul(&Expansion::difference(p.z, o.z)))
}

/// Whether `g`'s z axis lies on `f`'s z axis line, exactly: `Some(opposite)` when the
/// directions are equal or opposite and `g`'s origin is on `f`'s line.
pub(crate) fn on_axis(f: &Frame, g: &Frame) -> Option<bool> {
    let (d, e) = (*f.z(), *g.z());
    let opposite = if d.x == e.x && d.y == e.y && d.z == e.z {
        false
    } else if d.x == -e.x && d.y == -e.y && d.z == -e.z {
        true
    } else {
        return None;
    };
    let (o, q) = (f.origin(), g.origin());
    let (dx, dy, dz) = (
        Expansion::difference(q.x, o.x),
        Expansion::difference(q.y, o.y),
        Expansion::difference(q.z, o.z),
    );
    let cross = |a: f64, u: &Expansion, b: f64, v: &Expansion| {
        Expansion::of(a).mul(u).sub(&Expansion::of(b).mul(v)).sign()
    };
    let on = cross(d.y, &dz, d.z, &dy) == 0
        && cross(d.z, &dx, d.x, &dz) == 0
        && cross(d.x, &dy, d.y, &dx) == 0;
    on.then_some(opposite)
}

/// A box over the part of `s` inside the loop: the surface over the uv box of its pcurves.
fn loop_cover(s: &Surface, lp: &LoopRecord) -> Result<Extent3d, LocalError> {
    let mut uv: Option<Extent2d> = None;
    for u in &lp.uses {
        let b = match &u.geom {
            UseGeom::Pcurve { curve, interval } => {
                let p = curve.enclose_over(interval.min(), interval.max());
                Extent2d::from_intervals(span(p.x)?, span(p.y)?)
            }
            UseGeom::Point(p) => Extent2d::hull([*p]).ok_or(LocalDefect::NoBox)?,
        };
        uv = Some(uv.map_or(b, |a| a.union(b)));
    }
    let uv = uv.ok_or(LocalDefect::NoBox)?;
    s.box_over(uv).ok_or_else(|| LocalDefect::NoBox.into())
}

fn span(i: Ivl) -> Result<Extent1d, LocalError> {
    Extent1d::new(i.lo, i.hi).ok_or_else(|| LocalDefect::NoBox.into())
}

/// One run of a cycle: consecutive bounds on one neighbour.
#[derive(Clone)]
struct Run {
    face: FaceId,
    bounds: Vec<Bound>,
    /// The vertex at its end, where the next run starts.
    junction: VertexId,
}

/// The cycle `c` in runs, from a run's first bound; `None` when it lies on one face.
fn runs_of(c: &[Bound]) -> Option<Vec<Run>> {
    let n = c.len();
    let start =
        (0..n).find(|&i| c.get(i).map(|b| b.face) != c.get((i + n - 1) % n).map(|b| b.face))?;
    let mut runs: Vec<Run> = Vec::with_capacity(n.min(4));
    for k in 0..n {
        let b = *c.get((start + k) % n)?;
        match runs.last_mut() {
            Some(r) if r.face == b.face => {
                r.bounds.push(b);
                r.junction = b.to;
            }
            _ => runs.push(Run {
                face: b.face,
                bounds: vec![b],
                junction: b.to,
            }),
        }
    }
    Some(runs)
}

/// Whether the cycle `c` is one circle about its cylinder neighbour's axis, exactly (centre
/// on the axis line, plane square to it): the cylinder runs on past it without end.
fn unbounded(body: &Brep, c: &[Bound]) -> Result<bool, LocalError> {
    let [b] = c else { return Ok(false) };
    let face = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
    let Surface::Cylinder(cyl) = face.surface() else {
        return Ok(false);
    };
    let e = face
        .record()
        .loops
        .get(b.lp)
        .and_then(|l| l.uses.get(b.pos))
        .map(|u| u.edge)
        .ok_or(LocalDefect::Boundary)?;
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve {
        curve: Curve::Circle(circle),
        ..
    } = &edge.geometry().shape
    else {
        return Ok(false);
    };
    Ok(on_axis(cyl.frame(), circle.frame()).is_some())
}

/// Plans a collapse of the one cycle `c` (module docs).
fn collapse(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Extent3d, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let Some(runs) = runs_of(c) else {
        if unbounded(body, c)? {
            return Err(DeleteRefusal::GapDoesNotClose {
                faces: faces.to_vec(),
                why: NoClosure::Unbounded,
            }
            .into());
        }
        return Err(DeleteUnsupported::NeighbourCount {
            faces: faces.to_vec(),
            count: 1,
        }
        .into());
    };
    let k = runs.len();
    if k == 2
        && let Some(patch) = lens::close(work, faces, &runs, given, plan)?
    {
        return Ok(patch);
    }
    if k != 3 && k != 4 {
        return Err(DeleteUnsupported::NeighbourCount {
            faces: faces.to_vec(),
            count: k,
        }
        .into());
    }
    // One face on both opposite runs of four (a flat or keyway across a shaft or bore, CO28):
    // the face closes round on itself, so the only closure is the fuse with itself.
    let wraps = k == 4
        && (0..2).any(|t| runs.get(t).map(|r| r.face) == runs.get(t + 2).map(|r| r.face))
        && runs.iter().map(|r| r.face).collect::<BTreeSet<_>>().len() == 3;
    let mut seen = BTreeSet::new();
    for r in &runs {
        if !seen.insert(r.face) && !wraps {
            return Err(DeleteUnsupported::RepeatedNeighbour { face: r.face }.into());
        }
        let s = body
            .face(r.face)
            .ok_or_else(|| absent(r.face.into()))?
            .surface();
        if !matches!(s, Surface::Nurbs(_)) && !is_analytic(s) {
            return Err(DeleteUnsupported::Surface { face: r.face }.into());
        }
    }
    // A NURBS neighbour is continued past its domain by its end pieces before its meets are
    // sought, as the pin's fillet removal does (module docs, "Continued neighbours").
    for r in &runs {
        continue_nurbs(work, r.face)?;
    }
    // The spoke at each junction, and no other edge off the gap inside a run.
    let off_gap = |v: VertexId| -> Result<Vec<EdgeId>, LocalError> {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        Ok(vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .map(scx_brep::Edge::id)
            .collect())
    };
    let mut spokes: Vec<(EdgeId, Curve)> = Vec::new();
    // A ridge junction's second line edge, which slides with the spoke, and the face the two
    // ridge edges bound.
    let mut riders: Vec<(EdgeId, Curve)> = Vec::new();
    let mut ridge_faces: BTreeSet<FaceId> = BTreeSet::new();
    // Junctions with two edges off the gap and no ridge: kept, for a corner closure.
    let mut kept = 0;
    // Vertices inside a run met by the run face's own seam alone (#23106: a cylinder's seam
    // on a rim round's rail, the round cut by a notch): carried up the seam to the new edge.
    let mut carried: Vec<Carry> = Vec::new();
    for (i, r) in runs.iter().enumerate() {
        for (j, b) in r
            .bounds
            .iter()
            .enumerate()
            .take(r.bounds.len().saturating_sub(1))
        {
            match off_gap(b.to)?[..] {
                [] => {}
                [s] if k == 4 && work.fins(s).is_ok_and(|f| f == [r.face, r.face]) => {
                    carried.push(own_seam(body, i, j, b.to, s)?);
                }
                _ => return Err(junction_at(&carried, b.to)),
            }
        }
        let next = nth(&runs, (i + 1) % k)?.face;
        let off = off_gap(r.junction)?;
        let (s, ridge) = match off[..] {
            [s] => (s, None),
            [a, b] => match ridge(work, r.junction, [r.face, next], [a, b])? {
                Some((face, rider)) => (if rider == b { a } else { b }, Some((face, rider))),
                None if k == 3 => {
                    kept += 1;
                    continue;
                }
                None => return Err(junction_at(&carried, r.junction)),
            },
            _ => return Err(junction_at(&carried, r.junction)),
        };
        let fins = work.fins(s)?;
        let pair = ridge.is_some()
            || (fins[0] == r.face && fins[1] == next)
            || (fins[1] == r.face && fins[0] == next);
        if let Some((face, rider)) = ridge {
            let e = body.edge(rider).ok_or_else(|| absent(rider.into()))?;
            let EdgeShape::Curve { curve, .. } = &e.geometry().shape else {
                return Err(junction_at(&carried, r.junction));
            };
            riders.push((rider, curve.clone()));
            ridge_faces.insert(face);
        }
        let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
        let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
            return Err(junction_at(&carried, r.junction));
        };
        // Round a wrapping face, one rim edge may be the spoke at both its ends.
        let again = spokes.iter().any(|(e, _)| *e == s) && !wraps;
        if !pair || again || !shared_ok(body, plan, s, r.junction)? {
            return Err(junction_at(&carried, r.junction));
        }
        spokes.push((s, curve.clone()));
    }
    // A carried seam closes only on a four-run edge with no ridge: anything else keeps the
    // cause it had.
    if let Some(c) = carried.first()
        && (wraps || kept > 0 || !riders.is_empty())
    {
        return Err(junction_at(&carried, c.vertex));
    }
    if kept == k {
        return corner(work, faces, &runs, given.0, plan);
    }
    if kept > 0 {
        let j = runs
            .iter()
            .find(|r| off_gap(r.junction).is_ok_and(|o| o.len() == 2))
            .map_or(nth(&runs, 0)?.junction, |r| r.junction);
        return Err(DeleteUnsupported::Junction { vertex: j }.into());
    }
    let corners = work.work_box(&BTreeSet::new())?;
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let prior = placed(plan);
    for (e, curve) in &mut spokes {
        if let Some(on) = run_on(work, *e, curve, &corners)? {
            *curve = on;
        }
    }

    // The candidates: one point for three runs, each opposite pair for four.
    let mut found: Vec<Candidate> = Vec::new();
    if wraps {
        // Nothing meets: the repeated face is one surface with itself.
    } else if k == 3 {
        if let Some(cand) = meet_point(work, &runs, &spokes, &corners, &prior)? {
            found.push(cand);
        }
    } else {
        for t in 0..2 {
            match meet_edge(work, &runs, &spokes, &carried, &corners, t, &prior) {
                Ok(Some(cand)) => found.push(cand),
                Ok(None) => {}
                Err(LocalError::Unsupported(_) | LocalError::Refused(_)) if !carried.is_empty() => {
                    found.clear();
                    break;
                }
                Err(e) => return Err(e),
            }
        }
    }
    if let Some(c) = carried.first()
        && found.len() != 1
    {
        return Err(junction_at(&carried, c.vertex));
    }
    let cand = match found.len() {
        0 => {
            return fuse_pair(work, faces, &runs, &spokes, given.0, plan)?.ok_or_else(refuse);
        }
        1 => found.remove(0),
        _ => {
            return Err(DeleteUnsupported::Ambiguous {
                faces: faces.to_vec(),
            }
            .into());
        }
    };

    // Into the plan.
    let mut patch = Extent3d::hull(cand.places.values().copied()).ok_or(LocalDefect::NoBox)?;
    for (j, s) in &cand.survivor {
        if j != s {
            plan.merges.insert(*j, *s);
        }
    }
    for (v, p) in &cand.places {
        plan.points.insert(*v, *p);
    }
    let mut cand = cand;
    // Each spoke's added parts: how far its two faces grow along it.
    let mut grown: Vec<(EdgeId, Curve, f64, f64)> = Vec::new();
    if !riders.is_empty() {
        let moved: BTreeMap<VertexId, Point3> = cand
            .survivor
            .iter()
            .filter_map(|(j, s)| cand.places.get(s).map(|p| (*j, *p)))
            .collect();
        let Some(ridden) = extend(work, &riders, &moved, &prior)? else {
            return Err(refuse());
        };
        cand.spokes.extend(ridden);
        plan.ridges.extend(ridge_faces.iter().copied());
        plan.touched.extend(ridge_faces.iter().copied());
    }
    for (e, (curve, ivl)) in cand.spokes {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: own,
            interval: old,
        } = &edge.geometry().shape
        else {
            return Err(absent(e.into()));
        };
        // A spoke run on along another curve ([`run_on`]): its old run read on that curve,
        // between the feet of its old ends.
        let old = &if *own == curve {
            *old
        } else {
            let a = work.foot_on(&curve, own.point(old.min()))?.foot().at;
            let b = work.foot_on(&curve, own.point(old.max()))?.foot().at;
            Extent1d::new(a.min(b), a.max(b)).ok_or(LocalDefect::Boundary)?
        };
        // The part added to the spoke, with the new interval taken in the old one's period
        // (a closed spoke's new interval may come a whole turn on: a quarter turn's cap
        // meeting a torus).
        let near = match curve.domain().period() {
            Some(per) => {
                let turns = ((old.mid() - ivl.mid()) / per).round();
                Extent1d::new(ivl.min() + turns * per, ivl.max() + turns * per).unwrap_or(ivl)
            }
            None => ivl,
        };
        for (lo, hi, part) in growth(work, &curve, near, *old)? {
            patch = patch.union(part);
            grown.push((e, curve.clone(), lo, hi));
        }
        plan.spokes.insert(e, (curve, ivl));
    }
    collapse_reach(work, faces, &runs, &grown, cand.edge.as_ref(), given.0)?;
    for r in &runs {
        plan.touched.insert(r.face);
        if let Some(x) = work.wide.get(&r.face) {
            plan.wide.insert(r.face, x.clone());
        }
        for b in &r.bounds {
            let ed = plan.edits.entry((r.face, b.lp)).or_default();
            ed.out.insert(b.pos);
        }
    }
    if let Some(new) = &cand.edge {
        patch = patch.union(new.write(&runs, plan)?);
    }
    Ok(patch)
}

/// A collapse's growth against the reach given its neighbours (`PT39`): each run face with a
/// reach grows over its spokes' added parts and the new edge between its runs, and must keep
/// each point of them within its reach of the gap edges it had ([`farthest`]): a distance in
/// space, from the old edges rather than the whole old face, so never less than the face's own
/// growth. Where one does not, [`DeleteRefusal::InsufficientReach`] names every run face with
/// a reach, each with an upper bound of how far it grows (its own reach where that is enough).
fn collapse_reach(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    grown: &[(EdgeId, Curve, f64, f64)],
    edge: Option<&NewEdge>,
    reach: &BTreeMap<FaceId, Length>,
) -> Result<(), LocalError> {
    if !runs.iter().any(|r| reach.contains_key(&r.face)) {
        return Ok(());
    }
    let mut each = Vec::with_capacity(runs.len());
    for (i, r) in runs.iter().enumerate() {
        let mut pieces: Vec<(Curve, f64, f64)> = Vec::new();
        for (e, curve, lo, hi) in grown {
            if work.fins(*e)?.contains(&r.face) {
                pieces.push((curve.clone(), *lo, *hi));
            }
        }
        if let Some(ne) = edge
            && ne.runs.contains(&i)
        {
            for cut in &ne.cuts {
                pieces.push((ne.curve.clone(), cut.ivl.min(), cut.ivl.max()));
            }
        }
        each.push((r.face, bound_curves(work.body, &r.bounds)?, pieces));
    }
    grown_reach(work, faces, &each, reach)
}

/// A face, the old edges it grows from (each curve with its interval), and the parts it grows
/// to (each curve between two parameters): what [`grown_reach`] measures.
type Grown = (FaceId, Vec<(Curve, Extent1d)>, Vec<(Curve, f64, f64)>);

/// The curves of the edges `bounds` run on, each with its interval.
fn bound_curves(body: &Brep, bounds: &[Bound]) -> Result<Vec<(Curve, Extent1d)>, LocalError> {
    let mut old = Vec::with_capacity(bounds.len());
    for b in bounds {
        let u = bound_use(body, b)?;
        let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        if let EdgeShape::Curve {
            curve, interval, ..
        } = &e.geometry().shape
        {
            old.push((curve.clone(), *interval));
        }
    }
    Ok(old)
}

/// [`DeleteRefusal::InsufficientReach`] when a face of `each` given a reach grows beyond it:
/// each entry is a face, the old edges it grows from, and the parts it grows to ([`farthest`]).
/// The refusal names every face given a reach, sorted, with what it would need.
fn grown_reach(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    each: &[Grown],
    reach: &BTreeMap<FaceId, Length>,
) -> Result<(), LocalError> {
    let mut supports = Vec::new();
    let mut short = false;
    for (face, old, pieces) in each {
        let Some(&available) = reach.get(face) else {
            continue;
        };
        let need = farthest(work, pieces, old, available.mm())?;
        short |= need.is_some();
        supports.push(SupportReach {
            face: *face,
            available: Some(available),
            sufficient: need.map_or(available, Length::from_mm),
        });
    }
    if !short {
        return Ok(());
    }
    supports.sort_by_key(|s| s.face);
    Err(DeleteRefusal::InsufficientReach {
        faces: faces.to_vec(),
        supports,
    }
    .into())
}

/// How far the points of `pieces` (each a curve between two parameters) lie from the nearest
/// of the curve runs `old`, against `cap`: `None` when every point is within `cap` to the
/// intersection tolerance, else an upper bound of the farthest, within the tolerance of it.
///
/// Branch and bound on the pieces' parameters: a span's middle point gives its distance
/// exactly (the certified foot on each old run, [`Curve::invert_within`]), and every point of
/// the span lies within its box's diagonal of that point, so the distance plus the diagonal
/// bounds the span. The span with the greatest bound is halved until the bounds decide; a
/// span whose box is within the tolerance is not halved (its bound is its middle's distance).
/// A straight piece against a straight run is bounded by its ends instead (distance to a
/// convex set is convex along a line), so a piece that keeps its distance, as a collapse's new
/// edge beside the old one does, is decided at once rather than halved to the tolerance. Any
/// piece is also bounded to second order about its middle (the squared distance less the
/// squared norm is concave), so one that keeps its distance on a curve, as a ring beside the
/// rail it grew from, is halved only to the square root of the tolerance.
///
/// [`Curve::invert_within`]: scx_curve::Curve::invert_within
fn farthest(
    work: &mut Work<'_, '_>,
    pieces: &[(Curve, f64, f64)],
    old: &[(Curve, Extent1d)],
    cap: f64,
) -> Result<Option<f64>, LocalError> {
    struct Span {
        piece: usize,
        lo: f64,
        hi: f64,
        far: f64,
        bound: f64,
        whole: bool,
    }
    let tol = work.tol;
    // The distance from `p` to each old run, in `old`'s order, with its foot.
    let feet = |work: &mut Work<'_, '_>, p: Point3| {
        let mut d = Vec::with_capacity(old.len());
        for (c, ivl) in old {
            work.calls += 1;
            let foot = work.foot_within(c, p, Some(ivl))?;
            d.push((foot.foot().distance, foot.foot().point));
        }
        Ok::<_, LocalError>(d)
    };
    let nearest = |d: &[(f64, Point3)]| d.iter().map(|x| x.0).fold(f64::INFINITY, f64::min);
    let straight = old.iter().any(|(c, _)| matches!(c, Curve::Line(_)));
    let span = |work: &mut Work<'_, '_>, piece: usize, lo: f64, hi: f64| {
        let (curve, _, _) = nth(pieces, piece)?;
        let mid = 0.5 * (lo + hi);
        let p = curve.point(mid);
        let at_mid = feet(work, p)?;
        let mut far = nearest(&at_mid);
        let Some(&(_, q)) = at_mid.iter().find(|x| x.0 == far) else {
            return Err::<Span, LocalError>(LocalDefect::Boundary.into());
        };
        let size = enclose(curve, lo, hi)?.size().length();
        // The squared distance less the squared norm is concave (the distance to any set), so
        // over the span, `h` either side of the middle, with the curve's speed at most `v` and
        // its second derivative at most `a`, the squared distance is at most
        // `far^2 + 2 |(p - q).C'(mid)| h + (far a + v^2) h^2`: second order where the
        // distance keeps still, as a ring beside a ring.
        let jet = curve.enclose_derivs_over::<2>(Ivl::new(lo, hi));
        let mag = |v: &scx_num::vector3d::Vec3<Ivl>| {
            let [x, y, z] = [v.x.mag(), v.y.mag(), v.z.mag()];
            (x * x + y * y + z * z).sqrt()
        };
        let (v, a) = (mag(&jet.d[0]), mag(&jet.d[1]));
        let slope = (p - q).dot(curve.jet::<1>(mid, Approach::Above).d[0]).abs();
        let h = 0.5 * (hi - lo);
        let second = (far * far + 2.0 * slope * h + (far * a + v * v) * h * h).sqrt();
        let mut bound = if second.is_finite() {
            (far + size).min(second)
        } else {
            far + size
        };
        // A line's distance to a straight run (a convex set) is convex along it, so the
        // greater of its ends' distances to any one straight run bounds the span.
        if straight && matches!(curve, Curve::Line(_)) {
            let a = feet(work, curve.point(lo))?;
            let b = feet(work, curve.point(hi))?;
            far = far.max(nearest(&a)).max(nearest(&b));
            let ends = old
                .iter()
                .zip(a.iter().zip(&b))
                .filter(|((c, _), _)| matches!(c, Curve::Line(_)))
                .map(|(_, (x, y))| x.0.max(y.0))
                .fold(f64::INFINITY, f64::min);
            bound = bound.min(ends);
        }
        let tiny = size <= tol || !(lo < mid && mid < hi);
        if tiny {
            bound = far;
        }
        Ok(Span {
            piece,
            lo,
            hi,
            far,
            bound,
            whole: tiny || bound - far <= tol,
        })
    };
    let mut open = Vec::with_capacity(pieces.len());
    for (i, (_, lo, hi)) in pieces.iter().enumerate() {
        open.push(span(work, i, *lo, *hi)?);
    }
    let mut least = 0.0_f64;
    loop {
        work.stop.check().map_err(|_| LocalError::Stopped)?;
        least = open.iter().fold(least, |m, s| m.max(s.far));
        let Some((at, worst)) = open
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.bound.total_cmp(&b.1.bound))
        else {
            return Ok(None);
        };
        let top = worst.bound;
        if least > cap + tol {
            if top - least <= tol || worst.whole {
                return Ok(Some(top));
            }
        } else if top <= cap + tol || worst.whole {
            return Ok(None);
        }
        let s = open.swap_remove(at);
        let mid = 0.5 * (s.lo + s.hi);
        open.push(span(work, s.piece, s.lo, mid)?);
        open.push(span(work, s.piece, mid, s.hi)?);
    }
}

/// A round strip deleted with its ball corners ([`round_junction`]; the pin's
/// `remove_round_junction`, `solidcore-ops/src/trim.rs`, which extends the neighbours into the
/// one boundary loop): the cycle runs `[A, X1, Y1, B, X2, Y2]`, `A` and `B` the planes the strip
/// rolls on, `Xi` and `Yi` the other strips at corner `i`. `A` and `B` meet on a new edge
/// between points `P1` and `P2`, where the rails of `X1` on `A` and of `Y1` on `B` run on to
/// cross; at each corner `Xi` and `Yi` meet on a new edge from their shared corner vertex to
/// `Pi`, the rails run on to `Pi`, and the corner's two vertices on `A` and `B` merge there.
/// `None` for any other gap.
fn round_ends(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    c: &[Bound],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let kind = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
    let balls = faces
        .iter()
        .filter(|&&f| matches!(kind(f), Some(Surface::Sphere(_))))
        .count();
    if faces.len() != 3 || balls != 2 {
        return Ok(None);
    }
    let Some(runs) = runs_of(c) else {
        return Ok(None);
    };
    let plane = |r: &Run| matches!(kind(r.face), Some(Surface::Plane(_)));
    let cyl = |r: &Run| matches!(kind(r.face), Some(Surface::Cylinder(_)));
    if runs.len() != 6 || runs.iter().any(|r| r.bounds.len() != 1) {
        return Ok(None);
    }
    let Some(t) = (0..3).find(|&t| {
        (0..6).all(|i| {
            runs.get((t + i) % 6).is_some_and(|r| {
                if i.is_multiple_of(3) {
                    plane(r)
                } else {
                    cyl(r)
                }
            })
        })
    }) else {
        return Ok(None);
    };
    let r = |i: usize| nth(&runs, (t + i) % 6);
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    // The one edge off the gap at `v`, between faces `p` and `q`.
    let rail = |v: VertexId, p: FaceId, q: FaceId| -> Result<(EdgeId, Curve), LocalError> {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let off: Vec<_> = vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .collect();
        let [e] = off[..] else {
            return Err(DeleteUnsupported::Junction { vertex: v }.into());
        };
        let fins: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        let EdgeShape::Curve { curve, .. } = &e.geometry().shape else {
            return Err(DeleteUnsupported::Junction { vertex: v }.into());
        };
        if fins != BTreeSet::from([p, q]) {
            return Err(DeleteUnsupported::Junction { vertex: v }.into());
        }
        Ok((e.id(), curve.clone()))
    };
    let corners = work.work_box(&BTreeSet::new())?;
    let prior = placed(plan);
    let mut rails = Vec::with_capacity(4);
    let mut moved = BTreeMap::new();
    // Per corner: P, survivor, the X/Y meeting vertex.
    let mut ends = Vec::with_capacity(2);
    for e in [0, 3] {
        let (a, x, y, b) = (r(e)?.face, r(e + 1)?.face, r(e + 2)?.face, r(e + 3)?.face);
        let (va, vc, vb) = (r(e)?.junction, r(e + 1)?.junction, r(e + 2)?.junction);
        let (ra, rb) = (rail(va, a, x)?, rail(vb, y, b)?);
        let sb = work.surface_of(b)?.clone();
        let Some(p) = work.hit(&ra.1, &sb, point(va)?, &corners)? else {
            return Err(refuse());
        };
        if rb.1.invert(p, None)?.foot().distance > tol {
            return Err(refuse());
        }
        rails.push(ra);
        rails.push(rb);
        moved.insert(va, p);
        moved.insert(vb, p);
        ends.push((p, va.min(vb), [va, vb], vc));
    }
    let Some(spokes) = extend(work, &rails, &moved, &prior)? else {
        return Err(refuse());
    };
    // The new edges: A with B from P2 to P1 (forward on A), and Xi with Yi from Pi to the
    // corner vertex (forward on Xi).
    let [(p1, s1, _, _), (p2, s2, _, _)] = ends[..] else {
        return Err(LocalDefect::Boundary.into());
    };
    let mut made: Vec<(Curve, Extent1d, [VertexId; 2], usize, usize)> = Vec::with_capacity(3);
    let mut new_edge = |work: &mut Work<'_, '_>,
                        i: usize,
                        from: Point3,
                        to: Point3,
                        ends: [VertexId; 2]|
     -> Result<(), LocalError> {
        let (ri, rj) = (r(i)?, r(i + 1 + usize::from(i.is_multiple_of(3)) * 2)?);
        let ge = gap_edge(body, ri)?;
        let NewCurve::Pieces(pieces, _) = work.section(ge, ri.face, rj.face, &corners)? else {
            return Err(refuse());
        };
        let near = run_mid(body, ri)?;
        let on = |c: &Curve, q: Point3| c.invert(q, None).is_ok_and(|i| i.foot().distance <= tol);
        // The section may give one curve more than once (each sense of a conic); arcs of
        // one point set agree, and two different arcs as near `near` are ambiguous.
        let mut best: Option<(f64, Point3, Curve, Extent1d)> = None;
        let mut tie = false;
        for pc in &pieces {
            if !(on(&pc.curve, from) && on(&pc.curve, to)) {
                continue;
            }
            if i.is_multiple_of(3) && pc.contact == Contact::Tangent {
                return Err(DeleteUnsupported::TangentMeet { edge: ge }.into());
            }
            let Some((curve, ivl)) = arc(work, &pc.curve, from, to, near)? else {
                continue;
            };
            let mid = curve.point(0.5 * (ivl.min() + ivl.max()));
            let d = mid.distance(near);
            match &best {
                Some((_, bm, ..)) if mid.distance(*bm) <= tol => {}
                Some((bd, ..)) if (d - bd).abs() <= tol => tie = true,
                Some((bd, ..)) if d > *bd => {}
                _ => {
                    tie = false;
                    best = Some((d, mid, curve, ivl));
                }
            }
        }
        if tie {
            return Err(DeleteUnsupported::Ambiguous {
                faces: faces.to_vec(),
            }
            .into());
        }
        let Some((_, _, curve, ivl)) = best else {
            return Err(refuse());
        };
        made.push((
            curve,
            ivl,
            ends,
            (t + i) % 6,
            (t + i + 1 + usize::from(i.is_multiple_of(3)) * 2) % 6,
        ));
        Ok(())
    };
    new_edge(work, 0, p2, p1, [s2, s1])?;
    for (k, e) in [0, 3].into_iter().enumerate() {
        let (p, s, _, vc) = *nth(&ends, k)?;
        new_edge(work, e + 1, p, point(vc)?, [s, vc])?;
    }
    // Each rail's added parts, and each run's face against the reach: it grows over its
    // rails' added parts and to the new edges it takes.
    let mut grown = Vec::new();
    for (e, (curve, ivl)) in &spokes {
        let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
        let EdgeShape::Curve { interval: old, .. } = &edge.geometry().shape else {
            return Err(absent((*e).into()));
        };
        for (lo, hi, part) in growth(work, curve, *ivl, *old)? {
            grown.push((*e, curve.clone(), lo, hi, part));
        }
    }
    if runs.iter().any(|r| reach.contains_key(&r.face)) {
        let mut each = Vec::with_capacity(runs.len());
        for (k, run) in runs.iter().enumerate() {
            let mut pieces = Vec::new();
            for (e, curve, lo, hi, _) in &grown {
                if work.fins(*e)?.contains(&run.face) {
                    pieces.push((curve.clone(), *lo, *hi));
                }
            }
            for (curve, ivl, _, fwd, rev) in &made {
                if *fwd == k || *rev == k {
                    pieces.push((curve.clone(), ivl.min(), ivl.max()));
                }
            }
            each.push((run.face, bound_curves(body, &run.bounds)?, pieces));
        }
        grown_reach(work, faces, &each, reach)?;
    }

    // Into the plan.
    let mut patch = Extent3d::hull([p1, p2]).ok_or(LocalDefect::NoBox)?;
    for (p, s, vs, vc) in &ends {
        for v in vs {
            if v != s {
                plan.merges.insert(*v, *s);
            }
        }
        plan.points.insert(*s, *p);
        // The faces that meet the corner only at its kept vertex keep their loops.
        let vx = body.vertex(*vc).ok_or_else(|| absent((*vc).into()))?;
        for e in vx.edges() {
            for f in e.fins() {
                if !gone.contains(&f.face) && !runs.iter().any(|r| r.face == f.face) {
                    plan.ridges.insert(f.face);
                }
            }
        }
    }
    for (.., part) in grown {
        patch = patch.union(part);
    }
    plan.spokes.extend(spokes);
    for r in &runs {
        plan.touched.insert(r.face);
        for b in &r.bounds {
            plan.edits
                .entry((r.face, b.lp))
                .or_default()
                .out
                .insert(b.pos);
        }
    }
    for (curve, ivl, ends, fwd, rev) in made {
        patch = patch.union(enclose(&curve, ivl.min(), ivl.max())?);
        let idx = plan.edges.len();
        plan.edges.push((curve, ivl, ends));
        for (run, sense) in [(fwd, Sense::Forward), (rev, Sense::Reversed)] {
            let b0 = *nth(&nth(&runs, run)?.bounds, 0)?;
            plan.edits
                .entry((b0.face, b0.lp))
                .or_default()
                .new
                .entry(b0.pos)
                .or_default()
                .push((Ins::New(idx), sense));
        }
    }
    Ok(Some(patch))
}

/// A ridge junction (the pin's kernel `delete_faces`: three or more planes kept at a gap
/// vertex that all run through one line slide it along that line, `crates/kernel/src/
/// delete_face.rs`): the junction `v` between runs on faces `runs` has two edges off the gap,
/// both lines on one line, one between `runs[0]` and a plane `S`, the other between `runs[1]`
/// and `S`, with `v` between them on the line. Both runs' surfaces are planes holding the
/// line. The junction then slides along the line, as along a spoke between the runs: the
/// first edge is the spoke, the second rides with it. Returns `S` and the rider.
fn ridge(
    work: &mut Work<'_, '_>,
    v: VertexId,
    runs: [FaceId; 2],
    edges: [EdgeId; 2],
) -> Result<Option<(FaceId, EdgeId)>, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let line_of = |e: EdgeId| -> Option<scx_curve::Line> {
        match &body.edge(e)?.geometry().shape {
            EdgeShape::Curve {
                curve: Curve::Line(l),
                ..
            } => Some(*l),
            _ => None,
        }
    };
    let (Some(la), Some(lb)) = (line_of(edges[0]), line_of(edges[1])) else {
        return Ok(None);
    };
    // One line: each edge's far end on the other's line, and the vertex between them.
    let far = |e: EdgeId| -> Option<Point3> {
        let g = body.edge(e)?.geometry();
        let other = if g.ends[0] == v { g.ends[1] } else { g.ends[0] };
        Some(body.vertex(other)?.point())
    };
    let (Some(pa), Some(pb)) = (far(edges[0]), far(edges[1])) else {
        return Ok(None);
    };
    let at = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
    let on = |l: &scx_curve::Line, p: Point3| -> Result<bool, LocalError> {
        let c = Curve::Line(*l);
        Ok(c.invert(p, None)?.foot().distance <= tol)
    };
    if !on(&la, pb)? || !on(&lb, pa)? || (pa - at).dot(pb - at) >= 0.0 {
        return Ok(None);
    }
    let fa = work.fins(edges[0])?.to_vec();
    let fb = work.fins(edges[1])?.to_vec();
    let third = |fs: &[FaceId], run: FaceId| -> Option<FaceId> {
        match fs {
            [x, y] if *x == run => Some(*y),
            [x, y] if *y == run => Some(*x),
            _ => None,
        }
    };
    let (rider, s) = match (third(&fa, runs[0]), third(&fb, runs[1])) {
        (Some(s), Some(t)) if s == t => (edges[1], s),
        _ => match (third(&fa, runs[1]), third(&fb, runs[0])) {
            (Some(s), Some(t)) if s == t => (edges[0], s),
            _ => return Ok(None),
        },
    };
    let planar = |f: FaceId| {
        body.face(f)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    if !planar(s) || !planar(runs[0]) || !planar(runs[1]) {
        return Ok(None);
    }
    // Every plane holds the line: the far ends and the vertex lie on all three.
    for f in [s, runs[0], runs[1]] {
        let surface = work.surface_of(f)?.clone();
        for p in [pa, pb, at] {
            if work.foot(&surface, p)?.1 > tol {
                return Ok(None);
            }
        }
    }
    Ok(Some((s, rider)))
}

/// A corner closure (the pin's `remove_round_junction`, `crates/kernel/src/delete_face.rs`:
/// a ball corner's rounds extended until they meet, by ExtendSurface): three runs, every
/// junction kept with its two edges off the gap. The runs' surfaces meet at one point `T`
/// (the one nearest the junctions' centroid), and each junction takes a new edge to `T` on
/// the section of its two runs' surfaces; each run's face takes the two new edges at its
/// ends in place of its run. Faces at the junctions keep their loops.
fn corner(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Extent3d, LocalError> {
    let body = work.body;
    let tol = work.tol;
    let refuse = || -> LocalError {
        DeleteRefusal::GapDoesNotClose {
            faces: faces.to_vec(),
            why: NoClosure::NoMeet,
        }
        .into()
    };
    let corners = work.work_box(&BTreeSet::new())?;
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let mut js = Vec::with_capacity(3);
    for r in runs {
        js.push(point(r.junction)?);
    }
    let centroid = Point3::new(
        js.iter().map(|p| p.x).sum::<f64>() / 3.0,
        js.iter().map(|p| p.y).sum::<f64>() / 3.0,
        js.iter().map(|p| p.z).sum::<f64>() / 3.0,
    );
    // Each junction's section pieces through it.
    let mut through: Vec<Vec<Curve>> = Vec::with_capacity(3);
    for i in 0..3 {
        let (r, n) = (nth(runs, i)?, nth(runs, (i + 1) % 3)?);
        let j = *nth(&js, i)?;
        let NewCurve::Pieces(pieces, _) =
            work.section(gap_edge(body, r)?, r.face, n.face, &corners)?
        else {
            return Err(refuse());
        };
        let mut on = Vec::new();
        for pc in pieces {
            if pc.contact != Contact::Tangent && pc.curve.invert(j, None)?.foot().distance <= tol {
                on.push(pc.curve);
            }
        }
        through.push(on);
    }
    // T: junction 0's pieces hit by the third surface, nearest the centroid.
    let s2 = work.surface_of(nth(runs, 2)?.face)?.clone();
    let mut best: Option<(f64, Point3)> = None;
    let mut tie = false;
    for c in nth(&through, 0)?.clone() {
        let Some(t) = work.hit_toward(&c, &s2, *nth(&js, 0)?, Some(centroid), &corners)? else {
            continue;
        };
        let d = t.distance(centroid);
        match best {
            Some((bd, bt)) if (d - bd).abs() <= tol && bt.distance(t) > tol => tie = true,
            Some((bd, _)) if d >= bd => {}
            _ => {
                tie = false;
                best = Some((d, t));
            }
        }
    }
    let Some((_, t)) = best else {
        return Err(refuse());
    };
    if tie {
        return Err(DeleteUnsupported::Ambiguous {
            faces: faces.to_vec(),
        }
        .into());
    }
    for r in runs {
        let s = work.surface_of(r.face)?.clone();
        if work.foot(&s, t)?.1 > tol {
            return Err(refuse());
        }
    }
    // Each junction's new edge to T.
    let mut patch = Extent3d::hull([t, t]).ok_or(LocalDefect::NoBox)?;
    let mut made = Vec::with_capacity(3);
    for i in 0..3 {
        let j = *nth(&js, i)?;
        if j.distance(t) <= tol {
            return Err(refuse());
        }
        let mid = Point3::new(0.5 * (j.x + t.x), 0.5 * (j.y + t.y), 0.5 * (j.z + t.z));
        let mut found = None;
        for c in nth(&through, i)? {
            if c.invert(t, None)?.foot().distance > tol {
                continue;
            }
            if let Some(a) = arc(work, c, j, t, mid)? {
                found = Some(a);
                break;
            }
        }
        let Some((curve, ivl)) = found else {
            return Err(refuse());
        };
        patch = patch.union(enclose(&curve, ivl.min(), ivl.max())?);
        let idx = plan.edges.len();
        let v = nth(runs, i)?.junction;
        plan.edges.push((curve, ivl, [v, v]));
        made.push(idx);
    }
    // Each run's face grows from its run to the new edges at its ends.
    let mut each = Vec::with_capacity(3);
    for (i, r) in runs.iter().enumerate() {
        let mut pieces = Vec::with_capacity(2);
        for idx in [*nth(&made, (i + 2) % 3)?, *nth(&made, i)?] {
            let (c, ivl, _) = nth(&plan.edges, idx)?;
            pieces.push((c.clone(), ivl.min(), ivl.max()));
        }
        each.push((r.face, bound_curves(body, &r.bounds)?, pieces));
    }
    grown_reach(work, faces, &each, reach)?;
    plan.fresh
        .push((t, made.iter().map(|&idx| (idx, 1)).collect()));
    for (i, r) in runs.iter().enumerate() {
        plan.touched.insert(r.face);
        let b0 = *nth(&r.bounds, 0)?;
        let ed = plan.edits.entry((r.face, b0.lp)).or_default();
        for b in &r.bounds {
            ed.out.insert(b.pos);
        }
        let (before, after) = (*nth(&made, (i + 2) % 3)?, *nth(&made, i)?);
        let at = ed.new.entry(b0.pos).or_default();
        at.push((Ins::New(before), Sense::Forward));
        at.push((Ins::New(after), Sense::Reversed));
        // The faces at the junction, met only there.
        let vx = body
            .vertex(r.junction)
            .ok_or_else(|| absent(r.junction.into()))?;
        for e in vx.edges() {
            for f in e.fins() {
                if !faces.contains(&f.face) && !runs.iter().any(|x| x.face == f.face) {
                    plan.ridges.insert(f.face);
                }
            }
        }
    }
    Ok(patch)
}

/// A band's closure found, before it goes into the plan.
struct BandPlan {
    /// The cap and its bounds taken out (a whole loop, or its run).
    cap: (FaceId, Vec<Bound>),
    /// Every run's face and bounds taken out (the sides' and the ends').
    out: Vec<(FaceId, Vec<Bound>)>,
    /// Each side's first bound and its new edge: curve, interval, ends.
    sides: Vec<(Bound, Curve, Extent1d, [VertexId; 2])>,
    merges: BTreeMap<VertexId, VertexId>,
    places: BTreeMap<VertexId, Point3>,
    spokes: Extended,
}

/// Plans a band's closure (LO14): a strip of deleted faces between one cap face and a chain
/// of sides, as a rim round's rounds between a top and the walls. Two forms:
///
/// - **Closed.** Two cycles: the cap's whole loop, and the sides' cycle of `k >= 2` runs
///   with one spoke at each junction. Each spoke runs on to the cap's surface; each side
///   meets the cap on the closed-form section between its two junctions' points, and the cap's
///   loop becomes those edges.
/// - **Open.** One cycle of runs `[cap, end, side_1 .. side_k, end]`, `k >= 2`: as closed,
///   and at each end the end's two junctions merge where the spoke on the cap's side meets
///   the end side's surface (on the other spoke too), as a three-run collapse. `side_k` may be
///   `side_1` again, a plane a notch cuts (PF735), where the two new edges keep apart on their
///   line ([`follows`]).
///
/// `None` when the gap is not such a band or a meet is missing; every rotation of an open
/// cycle is tried and exactly one must close ([`DeleteUnsupported::Ambiguous`] otherwise).
fn band(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<Bound>],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Vec<Extent3d>>, LocalError> {
    let body = work.body;
    let found = match cycles {
        [c0, c1] => {
            let on_one = |c: &[Bound]| {
                c.first()
                    .is_some_and(|b| c.iter().all(|x| x.face == b.face))
            };
            let (cap, sides) = match (on_one(c0), on_one(c1)) {
                (true, false) => (c0, c1),
                (false, true) => (c1, c0),
                _ => return Ok(None),
            };
            let Some(runs) = runs_of(sides) else {
                return Ok(None);
            };
            band_try(work, faces, &runs, Some(cap), plan)?
        }
        [c] => {
            let Some(runs) = runs_of(c) else {
                return Ok(None);
            };
            let n = runs.len();
            let mut hits = Vec::new();
            for t in 0..n {
                let mut rot: Vec<Run> = Vec::with_capacity(n);
                for i in 0..n {
                    let r = nth(&runs, (t + i) % n)?;
                    rot.push(Run {
                        face: r.face,
                        bounds: r.bounds.clone(),
                        junction: r.junction,
                    });
                }
                if let Some(f) = band_try(work, faces, &rot, None, plan)? {
                    hits.push(f);
                }
            }
            if hits.len() > 1 {
                return Err(DeleteUnsupported::Ambiguous {
                    faces: faces.to_vec(),
                }
                .into());
            }
            hits.pop()
        }
        _ => None,
    };
    let Some(found) = found else {
        return Ok(None);
    };
    // Each spoke's added parts, and each face's growth against the reach: a face grows over
    // the added parts of its spokes and to the new edges it takes (a side its own, the cap
    // every side's).
    let mut grown = Vec::new();
    for (e, (curve, ivl)) in &found.spokes {
        let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
        let EdgeShape::Curve { interval: old, .. } = &edge.geometry().shape else {
            return Err(absent((*e).into()));
        };
        for (lo, hi, part) in growth(work, curve, *ivl, *old)? {
            grown.push((*e, curve.clone(), lo, hi, part));
        }
    }
    if found
        .out
        .iter()
        .chain([&found.cap])
        .any(|(f, _)| reach.contains_key(f))
    {
        let mut each = Vec::with_capacity(found.out.len() + 1);
        for (face, bounds) in found.out.iter().chain([&found.cap]) {
            let mut pieces = Vec::new();
            for (e, curve, lo, hi, _) in &grown {
                if work.fins(*e)?.contains(face) {
                    pieces.push((curve.clone(), *lo, *hi));
                }
            }
            for (b0, curve, ivl, _) in &found.sides {
                if b0.face == *face || found.cap.0 == *face {
                    pieces.push((curve.clone(), ivl.min(), ivl.max()));
                }
            }
            each.push((*face, bound_curves(body, bounds)?, pieces));
        }
        grown_reach(work, faces, &each, reach)?;
    }
    // Into the plan.
    let mut parts = Vec::new();
    for (v, p) in &found.places {
        parts.extend(Extent3d::hull([*p, *p]));
        plan.points.insert(*v, *p);
    }
    plan.merges
        .extend(found.merges.iter().map(|(a, b)| (*a, *b)));
    parts.extend(grown.into_iter().map(|(.., b)| b));
    plan.spokes.extend(found.spokes);
    for (face, bounds) in found.out.iter().chain([&found.cap]) {
        plan.touched.insert(*face);
        if let Some(x) = work.wide.get(face) {
            plan.wide.insert(*face, x.clone());
        }
        for b in bounds {
            plan.edits
                .entry((*face, b.lp))
                .or_default()
                .out
                .insert(b.pos);
        }
    }
    let mut made = Vec::with_capacity(found.sides.len());
    for (b0, curve, ivl, ends) in found.sides {
        parts.push(enclose(&curve, ivl.min(), ivl.max())?);
        let idx = plan.edges.len();
        plan.edges.push((curve, ivl, ends));
        plan.edits
            .entry((b0.face, b0.lp))
            .or_default()
            .new
            .entry(b0.pos)
            .or_default()
            .push((Ins::New(idx), Sense::Forward));
        made.push(idx);
    }
    // The cap runs the sides' chain backwards.
    let c0 = *nth(&found.cap.1, 0)?;
    let at = plan.edits.entry((c0.face, c0.lp)).or_default();
    for idx in made.into_iter().rev() {
        at.new
            .entry(c0.pos)
            .or_default()
            .push((Ins::New(idx), Sense::Reversed));
    }
    Ok(Some(parts))
}

/// One band closure of `runs` (with `cap` the cap's cycle, closed; else `runs[0]` is the cap
/// and `runs[1]`, `runs[n - 1]` the ends), or `None` (docs of [`band`]).
fn band_try(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    cap: Option<&Vec<Bound>>,
    plan: &Plan,
) -> Result<Option<BandPlan>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let n = runs.len();
    let (cap_face, cap_bounds, sides): (FaceId, Vec<Bound>, Vec<usize>) = if let Some(c) = cap {
        if n < 2 {
            return Ok(None);
        }
        (nth(c, 0)?.face, c.clone(), (0..n).collect())
    } else {
        if n < 5 {
            return Ok(None);
        }
        let r0 = nth(runs, 0)?;
        (r0.face, r0.bounds.clone(), (2..n - 1).collect())
    };
    // The cap and the sides: surfaces the sections and hits take; sides distinct, but an open
    // chain may come back to the plane it left (a notch in one of the sides it goes round).
    let mut seen = BTreeSet::from([cap_face]);
    let mut back = false;
    for &i in &sides {
        let f = nth(runs, i)?.face;
        if !seen.insert(f) {
            back = cap.is_none()
                && i == n - 2
                && f == nth(runs, 2)?.face
                && matches!(work.surface_of(f)?, Surface::Plane(_));
            if !back {
                return Ok(None);
            }
        }
    }
    if cap.is_none() {
        for i in [1, n - 1] {
            if seen.contains(&nth(runs, i)?.face) {
                return Ok(None);
            }
        }
    }
    for f in &seen {
        let s = work.surface_of(*f)?;
        let nurbs = matches!(s, Surface::Nurbs(_));
        if !(nurbs || is_analytic(s)) || matches!(s, Surface::Sphere(_) | Surface::Torus(_)) {
            return Ok(None);
        }
        if nurbs {
            continue_nurbs(work, *f)?;
        }
    }
    let off_gap = |v: VertexId| -> Result<Vec<EdgeId>, LocalError> {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        Ok(vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .map(scx_brep::Edge::id)
            .collect())
    };
    // Nothing off the gap inside a run or round the cap's loop; one spoke per junction.
    for r in runs {
        for b in r.bounds.iter().take(r.bounds.len().saturating_sub(1)) {
            if !off_gap(b.to)?.is_empty() {
                return Ok(None);
            }
        }
    }
    if let Some(c) = cap {
        for b in c {
            if !off_gap(b.to)?.is_empty() {
                return Ok(None);
            }
        }
    }
    let mut spokes: Vec<(EdgeId, Curve)> = Vec::with_capacity(n);
    for (i, r) in runs.iter().enumerate() {
        let next = nth(runs, (i + 1) % n)?.face;
        let [s] = off_gap(r.junction)?[..] else {
            return Ok(None);
        };
        let fins = work.fins(s)?;
        let pair = (fins[0] == r.face && fins[1] == next) || (fins[1] == r.face && fins[0] == next);
        let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
        let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
            return Ok(None);
        };
        if !pair || !shared_ok(body, plan, s, r.junction)? {
            return Ok(None);
        }
        spokes.push((s, curve.clone()));
    }
    let corners = work.work_box(&BTreeSet::new())?;
    let tol = work.tol;
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let cap_s = work.surface_of(cap_face)?.clone();
    // Where junction `i`'s spoke meets `s`, `None` if it does not.
    let meet =
        |work: &mut Work<'_, '_>, i: usize, s: &Surface| -> Result<Option<Point3>, LocalError> {
            let j = nth(runs, i)?.junction;
            work.hit(&nth(&spokes, i)?.1, s, point(j)?, &corners)
        };
    let mut merges = BTreeMap::new();
    let mut places = BTreeMap::new();
    let mut moved = BTreeMap::new();
    // The chain's points and vertices: one per side end.
    let mut chain: Vec<(VertexId, Point3)> = Vec::with_capacity(sides.len() + 1);
    if cap.is_some() {
        for i in 0..n {
            let Some(p) = meet(work, i, &cap_s)? else {
                return Ok(None);
            };
            let j = nth(runs, i)?.junction;
            places.insert(j, p);
            moved.insert(j, p);
        }
        let last = nth(runs, n - 1)?.junction;
        chain.push((last, *places.get(&last).ok_or(LocalDefect::Boundary)?));
        for i in 0..n {
            let j = nth(runs, i)?.junction;
            chain.push((j, *places.get(&j).ok_or(LocalDefect::Boundary)?));
        }
    } else {
        // An end: junctions `a` (cap | end) and `b` (end | side) merge where spoke `a` meets
        // the side `x` (also on spoke `b`).
        let mut end = |work: &mut Work<'_, '_>,
                       a: usize,
                       b: usize,
                       x: usize|
         -> Result<Option<(VertexId, Point3)>, LocalError> {
            let sx = work.surface_of(nth(runs, x)?.face)?.clone();
            let Some(p) = meet(work, a, &sx)? else {
                return Ok(None);
            };
            if work.foot_on(&nth(&spokes, b)?.1, p)?.foot().distance > tol {
                return Ok(None);
            }
            let (ja, jb) = (nth(runs, a)?.junction, nth(runs, b)?.junction);
            let keep = ja.min(jb);
            for j in [ja, jb] {
                moved.insert(j, p);
                if j != keep {
                    merges.insert(j, keep);
                }
            }
            places.insert(keep, p);
            Ok(Some((keep, p)))
        };
        let Some(first) = end(work, 0, 1, 2)? else {
            return Ok(None);
        };
        let Some(last) = end(work, n - 1, n - 2, n - 2)? else {
            return Ok(None);
        };
        chain.push(first);
        for i in 2..n - 2 {
            let Some(p) = meet(work, i, &cap_s)? else {
                return Ok(None);
            };
            let j = nth(runs, i)?.junction;
            places.insert(j, p);
            moved.insert(j, p);
            chain.push((j, p));
        }
        chain.push(last);
    }
    // Spokes once each (a cap's edge between the two ends is the spoke at both).
    let mut once: Vec<(EdgeId, Curve)> = Vec::with_capacity(n);
    for s in &spokes {
        if !once.iter().any(|o| o.0 == s.0) {
            once.push(s.clone());
        }
    }
    let Some(extended) = extend(work, &once, &moved, &placed(plan))? else {
        return Ok(None);
    };
    // Each side meets the cap between its chain points.
    let mut made = Vec::with_capacity(sides.len());
    for (k, &i) in sides.iter().enumerate() {
        let r = nth(runs, i)?;
        let ((va, pa), (vb, pb)) = (*nth(&chain, k)?, *nth(&chain, k + 1)?);
        if pa.distance(pb) <= tol {
            return Ok(None);
        }
        let gap = gap_edge(body, r)?;
        let NewCurve::Pieces(pieces, _) = work.section(gap, r.face, cap_face, &corners)? else {
            return Ok(None);
        };
        // Feet by the operation's inversion, which a traced (NURBS) piece needs.
        let mut through = None;
        for pc in &pieces {
            if pc.contact == Contact::Tangent {
                continue;
            }
            let on = |work: &mut Work<'_, '_>, p: Point3| -> Result<bool, LocalError> {
                Ok(work.foot_on(&pc.curve, p)?.foot().distance <= tol)
            };
            if on(work, pa)? && on(work, pb)? {
                through = Some(pc);
                break;
            }
        }
        let Some(pc) = through else {
            return Ok(None);
        };
        let Some((curve, ivl)) = arc(work, &pc.curve, pa, pb, run_mid(body, r)?)? else {
            return Ok(None);
        };
        made.push((*nth(&r.bounds, 0)?, curve, ivl, [va, vb]));
    }
    if back
        && let [(_, first, i, _), .., (_, last, j, _)] = &made[..]
        && !follows(first, *i, last, *j, tol)?
    {
        return Ok(None);
    }
    let out = runs
        .iter()
        .enumerate()
        .filter(|(i, _)| cap.is_some() || *i != 0)
        .map(|(_, r)| (r.face, r.bounds.clone()))
        .collect();
    Ok(Some(BandPlan {
        cap: (cap_face, cap_bounds),
        out,
        sides: made,
        merges,
        places,
        spokes: extended,
    }))
}

/// Whether two edges on one line run one way along it, `last` ending more than `tol` before
/// `first` starts: the ends of a chain that comes back to the plane it left.
fn follows(
    first: &Curve,
    i: Extent1d,
    last: &Curve,
    j: Extent1d,
    tol: f64,
) -> Result<bool, LocalError> {
    let at = |p: Point3| -> Result<f64, LocalError> { Ok(first.invert(p, None)?.foot().at) };
    let (from, to) = (last.point(j.min()), last.point(j.max()));
    let (s0, s1) = (at(from)?, at(to)?);
    Ok(matches!(first, Curve::Line(_))
        && s0 < s1
        && s1 < i.min()
        && to.distance(first.point(i.min())) > tol)
}

/// The middle of a run's middle gap edge.
fn run_mid(body: &Brep, r: &Run) -> Result<Point3, LocalError> {
    let b = nth(&r.bounds, r.bounds.len() / 2)?;
    let e = body
        .face(b.face)
        .and_then(|f| f.record().loops.get(b.lp))
        .and_then(|l| l.uses.get(b.pos))
        .map(|u| u.edge)
        .ok_or(LocalDefect::Boundary)?;
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
        return Err(LocalDefect::Boundary.into());
    };
    Ok(curve.point(0.5 * (interval.min() + interval.max())))
}

/// A new edge on `c`, the curve of spoke `s` (an edge with `from` at one end), from `from` to
/// `to`, both on it within the tolerance: its curve, interval, ends and the sense that runs it
/// from `from`. `None` when either point is off the curve or they coincide on it.
///
/// A periodic spoke (a circle, as a cap's rim between two flats; CO28) runs on from `from`
/// away from its own interval, so the new edge is the part of the circle the spoke does not
/// cover that starts at `from`: from its high end forwards, or from its low end backwards,
/// to `to`'s parameter read in that part, or round to the spoke's own other end (one rim
/// edge left round a single flat). `None` for a closed spoke or a `to` inside the spoke.
type Straight = (Curve, Extent1d, [VertexId; 2], Sense);

fn straight(
    work: &Work<'_, '_>,
    s: EdgeId,
    c: &Curve,
    from: VertexId,
    to: VertexId,
) -> Result<Option<Straight>, LocalError> {
    if let Some(per) = c.domain().period() {
        return onward(work, s, c, per, from, to);
    }
    let point = |v: VertexId| -> Result<Point3, LocalError> {
        Ok(work.body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
    };
    let (ip, iq) = (c.invert(point(from)?, None)?, c.invert(point(to)?, None)?);
    let (fp, fq) = (ip.foot(), iq.foot());
    if fp.distance > work.tol || fq.distance > work.tol {
        return Ok(None);
    }
    let (tp, tq) = (fp.at, fq.at);
    let (lo, hi, ends, sense) = if tp < tq {
        (tp, tq, [from, to], Sense::Forward)
    } else if tq < tp {
        (tq, tp, [to, from], Sense::Reversed)
    } else {
        return Ok(None);
    };
    Ok(Extent1d::new(lo, hi).map(|i| (c.clone(), i, ends, sense)))
}

/// [`straight`] on a periodic spoke: the arc on from `from` (module docs of [`straight`]).
fn onward(
    work: &Work<'_, '_>,
    s: EdgeId,
    c: &Curve,
    per: f64,
    from: VertexId,
    to: VertexId,
) -> Result<Option<Straight>, LocalError> {
    let edge = work.body.edge(s).ok_or_else(|| absent(s.into()))?;
    let EdgeShape::Curve { interval, .. } = &edge.geometry().shape else {
        return Ok(None);
    };
    let [v0, v1] = edge.geometry().ends;
    if v0 == v1 {
        return Ok(None);
    }
    let q = work
        .body
        .vertex(to)
        .ok_or_else(|| absent(to.into()))?
        .point();
    let inv = c.invert(q, None)?;
    let foot = inv.foot();
    if foot.distance > work.tol {
        return Ok(None);
    }
    let (lo, hi) = (interval.min(), interval.max());
    // `to`'s parameter in the part of the turn the spoke leaves free, `(hi, lo + per)`; the
    // spoke's own other end closes the turn.
    let t = if [from, to] == [v1, v0] {
        lo + per
    } else if [from, to] == [v0, v1] {
        hi
    } else {
        let mut t = foot.at;
        t -= ((t - hi) / per).floor() * per;
        if t <= hi || t >= lo + per {
            return Ok(None);
        }
        t
    };
    let (ivl, ends, sense) = if from == v1 {
        (Extent1d::new(hi, t), [from, to], Sense::Forward)
    } else if from == v0 {
        (Extent1d::new(t - per, lo), [to, from], Sense::Reversed)
    } else {
        return Ok(None);
    };
    Ok(ivl.map(|i| (c.clone(), i, ends, sense)))
}

/// A four-run cycle whose opposite runs `t` and `t + 2` lie on one surface (exactly,
/// [`one_surface`]; LO12) closes by fusing them: the other two runs' faces each take a new
/// edge straight on along the spoke at the run's start to the next junction, the far one of
/// the pair takes those two edges and the near one's run (kept, reversed) in place of its own
/// run, and the heal merges the pair into one face. `None` when no pair is one surface or a
/// spoke's line does not reach the next junction; two pairs closing is ambiguous.
fn fuse_pair(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    reach: &BTreeMap<FaceId, Length>,
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    if runs.len() != 4 {
        return Ok(None);
    }
    let body = work.body;
    let mut found = Vec::new();
    for t in 0..2 {
        let (a, b, c, d) = (
            nth(runs, t)?,
            nth(runs, t + 1)?,
            nth(runs, t + 2)?,
            nth(runs, (t + 3) % 4)?,
        );
        if !one_surface(work, a.face, c.face)? {
            continue;
        }
        let (sb, sd) = (nth(spokes, t)?, nth(spokes, t + 2)?);
        let eb = straight(work, sb.0, &sb.1, a.junction, b.junction)?;
        let ed = straight(work, sd.0, &sd.1, c.junction, d.junction)?;
        if let (Some(eb), Some(ed)) = (eb, ed) {
            found.push((t, eb, ed));
        }
    }
    let (t, eb, ed) = match found.len() {
        0 => return Ok(None),
        1 => found.remove(0),
        _ => {
            return Err(DeleteUnsupported::Ambiguous {
                faces: faces.to_vec(),
            }
            .into());
        }
    };
    let prior = placed(plan);
    let moved = runs.iter().any(|r| prior.contains_key(&r.junction));
    if moved || spokes.iter().any(|(e, _)| plan.spokes.contains_key(e)) {
        return Err(DeleteUnsupported::Interacting {
            face: *nth(faces, 0)?,
        }
        .into());
    }
    let (a, b, c, d) = (
        nth(runs, t)?,
        nth(runs, t + 1)?,
        nth(runs, t + 2)?,
        nth(runs, (t + 3) % 4)?,
    );
    // The side faces grow from their runs to the new edges; the pair, one face once fused,
    // grows from either run to both.
    let (pb, pd) = (
        (eb.0.clone(), eb.1.min(), eb.1.max()),
        (ed.0.clone(), ed.1.min(), ed.1.max()),
    );
    let mut pair = bound_curves(body, &a.bounds)?;
    pair.extend(bound_curves(body, &c.bounds)?);
    let each = [
        (a.face, pair.clone(), vec![pb.clone(), pd.clone()]),
        (b.face, bound_curves(body, &b.bounds)?, vec![pb.clone()]),
        (c.face, pair, vec![pb, pd.clone()]),
        (d.face, bound_curves(body, &d.bounds)?, vec![pd]),
    ];
    grown_reach(work, faces, &each, reach)?;
    let patch =
        enclose(&eb.0, eb.1.min(), eb.1.max())?.union(enclose(&ed.0, ed.1.min(), ed.1.max())?);
    let (ib, id) = (plan.edges.len(), plan.edges.len() + 1);
    let (sb, sd) = (eb.3, ed.3);
    plan.edges.push((eb.0, eb.1, eb.2));
    plan.edges.push((ed.0, ed.1, ed.2));
    // The far face's run: back along the first new edge, the near run reversed, back along
    // the second.
    let mut back = vec![(Ins::New(ib), sb.reversed())];
    for x in a.bounds.iter().rev() {
        let u = bound_use(body, x)?;
        back.push((Ins::Old(u.edge), u.sense.reversed()));
        plan.kept.insert(u.edge);
    }
    back.push((Ins::New(id), sd.reversed()));
    for (r, ins) in [
        (b, vec![(Ins::New(ib), sb)]),
        (c, back),
        (d, vec![(Ins::New(id), sd)]),
    ] {
        plan.touched.insert(r.face);
        let b0 = *nth(&r.bounds, 0)?;
        let ed = plan.edits.entry((r.face, b0.lp)).or_default();
        ed.out.extend(r.bounds.iter().map(|x| x.pos));
        ed.new.entry(b0.pos).or_default().extend(ins);
    }
    plan.open.extend(spokes.iter().map(|(e, _)| *e));
    plan.fuse.push((a.face, c.face));
    Ok(Some(patch))
}

/// Where earlier closures placed each vertex they moved, merged ones included.
fn placed(plan: &Plan) -> BTreeMap<VertexId, Point3> {
    let mut out = plan.points.clone();
    for (absorbed, survivor) in &plan.merges {
        if let Some(p) = plan.points.get(survivor) {
            out.insert(*absorbed, *p);
        }
    }
    out
}

/// Whether spoke `s`, met at `at`, is free for this closure: unclaimed, or claimed by an
/// earlier closure only at its other end (a spoke running between two gaps, as a side's top
/// edge between two deleted corner rounds).
fn shared_ok(body: &Brep, plan: &Plan, s: EdgeId, at: VertexId) -> Result<bool, LocalError> {
    if !plan.spokes.contains_key(&s) {
        return Ok(true);
    }
    let edge = body.edge(s).ok_or_else(|| absent(s.into()))?;
    let [v0, v1] = edge.geometry().ends;
    let other = if v0 == at { v1 } else { v0 };
    Ok(v0 != v1
        && !plan.points.contains_key(&at)
        && !plan.merges.contains_key(&at)
        && (plan.points.contains_key(&other) || plan.merges.contains_key(&other)))
}

/// A closure found: where the junctions go and what the spokes become.
struct Candidate {
    /// Each junction's survivor.
    survivor: BTreeMap<VertexId, VertexId>,
    /// Each survivor's point.
    places: BTreeMap<VertexId, Point3>,
    spokes: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// The new edge, in pieces where seams were carried onto it.
    edge: Option<NewEdge>,
}

/// Three runs closing at one point: spoke 0 meets the third face.
fn meet_point(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    corners: &[Point3; 8],
    prior: &BTreeMap<VertexId, Point3>,
) -> Result<Option<Candidate>, LocalError> {
    let body = work.body;
    let j0 = body
        .vertex(nth(runs, 0)?.junction)
        .ok_or(LocalDefect::Boundary)?;
    let s2 = work.surface_of(nth(runs, 2)?.face)?.clone();
    let Some(p) = work.hit(&nth(spokes, 0)?.1, &s2, j0.point(), corners)? else {
        return Ok(None);
    };
    for r in runs {
        let s = work.surface_of(r.face)?.clone();
        if work.foot(&s, p)?.1 > work.tol {
            return Ok(None);
        }
    }
    let keep = runs
        .iter()
        .map(|r| r.junction)
        .min()
        .ok_or(LocalDefect::Boundary)?;
    let moved: BTreeMap<VertexId, Point3> = runs.iter().map(|r| (r.junction, p)).collect();
    let Some(spokes) = extend(work, spokes, &moved, prior)? else {
        return Ok(None);
    };
    Ok(Some(Candidate {
        survivor: runs.iter().map(|r| (r.junction, keep)).collect(),
        places: BTreeMap::from([(keep, p)]),
        spokes,
        edge: None,
    }))
}

/// The curve a NURBS spoke runs on past its knots: the piece of its two faces' meet (their
/// surfaces as the operation holds them, a NURBS neighbour's continued) through both its
/// ends, turned to run as it does. The pin extends the surfaces and intersects them
/// (`RingFilletRemoval::find_side_edge_extension`, `SmFeatureExecutive`'s extended
/// surfaces); a NURBS edge curve itself stops at its knots, so a meet past them is found on
/// the faces' meet. `None` for any other curve, which runs on as it is, and where no piece
/// passes through both ends (the spoke keeps its curve, as before).
fn run_on(
    work: &mut Work<'_, '_>,
    e: EdgeId,
    curve: &Curve,
    corners: &[Point3; 8],
) -> Result<Option<Curve>, LocalError> {
    if !matches!(curve, Curve::Nurbs(_)) {
        return Ok(None);
    }
    let edge = work.body.edge(e).ok_or_else(|| absent(e.into()))?;
    let EdgeShape::Curve { interval, .. } = &edge.geometry().shape else {
        return Ok(None);
    };
    let (t0, t1) = (interval.min(), interval.max());
    let ends = [curve.point(t0), curve.point(t1)];
    let [fa, fb] = work.fins(e)?;
    let NewCurve::Pieces(pieces, _) = work.section(e, fa, fb, corners)? else {
        return Ok(None);
    };
    // Each end is on the meet within the tolerance or within its vertex's recorded accuracy,
    // whichever is wider: a vertex recorded off its edges by that much stands for any point
    // so near (a rolling ball's corner read from a file).
    let reach = |v: VertexId| -> Result<f64, LocalError> {
        let x = work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let acc = x.accuracy().map_or(0.0, |r| r.acc.length().mm());
        Ok(work.tol.max(acc))
    };
    let [v0, v1] = edge.geometry().ends;
    let on = [(ends[0], reach(v0)?), (ends[1], reach(v1)?)];
    let Some(pc) = piece_through(work, &pieces, &on) else {
        return Ok(None);
    };
    let on = pc.curve.clone();
    let a = work.foot_on(&on, ends[0])?.foot().at;
    let b = work.foot_on(&on, ends[1])?.foot().at;
    // Its run from the first end toward the second, as the spoke's; a closed meet by its
    // direction there.
    let ahead = if on.domain().period().is_none() {
        b > a
    } else {
        let d = curve.jet::<1>(t0, Approach::Above).d[0];
        on.jet::<1>(a, Approach::Above).d[0].dot(d) > 0.0
    };
    Ok(Some(if ahead { on } else { on.reversed() }))
}

/// Four runs closing to an edge between runs `t` and `t + 2`.
fn meet_edge(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    carried: &[Carry],
    corners: &[Point3; 8],
    t: usize,
    prior: &BTreeMap<VertexId, Point3>,
) -> Result<Option<Candidate>, LocalError> {
    let body = work.body;
    let at = |i: usize| i % 4;
    let tol = work.tol;
    // Point A where runs t, t+1, t+2 meet; point B where t+2, t+3, t meet.
    let mut pts = Vec::with_capacity(2);
    for (i, far, also) in [(t, at(t + 2), at(t + 1)), (at(t + 2), t, at(t + 3))] {
        let j = nth(runs, i)?.junction;
        let old = body.vertex(j).ok_or_else(|| absent(j.into()))?.point();
        let s = work.surface_of(nth(runs, far)?.face)?.clone();
        let Some(p) = work.hit(&nth(spokes, i)?.1, &s, old, corners)? else {
            return Ok(None);
        };
        // On the other spoke of the pair too (not another branch of the same surfaces).
        let other = &nth(spokes, also)?.1;
        if work.foot_on(other, p)?.foot().distance > tol {
            return Ok(None);
        }
        pts.push(p);
    }
    let [pa, pb] = pts[..] else {
        return Err(LocalDefect::Boundary.into());
    };
    if pa.distance(pb) <= tol {
        return Ok(None);
    }
    let (ja, jb) = (
        [nth(runs, t)?.junction, nth(runs, at(t + 1))?.junction],
        [
            nth(runs, at(t + 2))?.junction,
            nth(runs, at(t + 3))?.junction,
        ],
    );
    let (va, vb) = (ja[0].min(ja[1]), jb[0].min(jb[1]));
    // A carried seam stands on run t or t + 2 and runs up to the other's surface.
    let mut lifted: Vec<(Point3, &Carry)> = Vec::with_capacity(carried.len());
    for c in carried {
        let far = if c.run == t {
            at(t + 2)
        } else if c.run == at(t + 2) {
            t
        } else {
            return Ok(None);
        };
        let s = work.surface_of(nth(runs, far)?.face)?.clone();
        let old = body
            .vertex(c.vertex)
            .ok_or_else(|| absent(c.vertex.into()))?
            .point();
        let Some(q) = work.hit(&c.curve, &s, old, corners)? else {
            return Ok(None);
        };
        lifted.push((q, c));
    }
    let mut moved = BTreeMap::new();
    for j in ja {
        moved.insert(j, pa);
    }
    for j in jb {
        moved.insert(j, pb);
    }
    for (q, c) in &lifted {
        moved.insert(c.vertex, *q);
    }
    let mut all = spokes.to_vec();
    all.extend(carried.iter().map(|c| (c.seam, c.curve.clone())));
    let Some(spokes) = extend(work, &all, &moved, prior)? else {
        return Ok(None);
    };
    // The new edge on runs t and t+2's surfaces, from B to A.
    let (ft, fo) = (nth(runs, t)?.face, nth(runs, at(t + 2))?.face);
    let gap_edge = gap_edge(body, nth(runs, t)?)?;
    let NewCurve::Pieces(pieces, _) = work.section(gap_edge, ft, fo, corners)? else {
        return Ok(None);
    };
    let on: Vec<Point3> = [pa, pb]
        .into_iter()
        .chain(lifted.iter().map(|(q, _)| *q))
        .collect();
    let on: Vec<(Point3, f64)> = on.into_iter().map(|p| (p, work.tol)).collect();
    let Some(pc) = piece_through(work, &pieces, &on) else {
        return Ok(None);
    };
    if pc.contact == Contact::Tangent {
        return Err(DeleteUnsupported::TangentMeet { edge: gap_edge }.into());
    }
    // The new edge stands for run t, so it is the arc on the deleted strip's side: the one
    // whose middle is nearest the middle of run t's gap edge. The junctions' centroid is not
    // that side when the strip turns more than half way round (a round of three quarters of a
    // post's rim, the pin's #17650): its ends' centroid lies off the short arc's middle. With
    // seams carried, the arc through their new points.
    let (curve, ivl) = if lifted.is_empty() {
        let near = edge_middle(body, gap_edge)?;
        let Some(a) = arc(work, &pc.curve, pb, pa, near)? else {
            return Ok(None);
        };
        a
    } else {
        let qs: Vec<Point3> = lifted.iter().map(|(q, _)| *q).collect();
        let Some(a) = arc_through(work, &pc.curve, pb, pa, &qs)? else {
            return Ok(None);
        };
        a
    };
    let Some(cuts) = cut_at(work, &curve, ivl, &lifted, [vb, va], [t, at(t + 2)])? else {
        return Ok(None);
    };
    let mut survivor = BTreeMap::new();
    for j in ja {
        survivor.insert(j, va);
    }
    for j in jb {
        survivor.insert(j, vb);
    }
    let mut places = BTreeMap::from([(va, pa), (vb, pb)]);
    places.extend(lifted.iter().map(|(q, c)| (c.vertex, *q)));
    Ok(Some(Candidate {
        survivor,
        places,
        spokes,
        edge: Some(NewEdge {
            curve,
            cuts,
            runs: [t, at(t + 2)],
        }),
    }))
}

/// A vertex inside a run met by the run face's own seam alone (#23106: a cylinder's seam on a
/// rim round's rail), carried up the seam to the new edge, which it cuts.
struct Carry {
    /// The run it stands in.
    run: usize,
    /// The bound of the run (by its index in the run) that ends at it.
    after: usize,
    vertex: VertexId,
    seam: EdgeId,
    curve: Curve,
}

/// The carry of `vertex`, met by `seam` inside run `run` after its bound `after`.
fn own_seam(
    body: &Brep,
    run: usize,
    after: usize,
    vertex: VertexId,
    seam: EdgeId,
) -> Result<Carry, LocalError> {
    let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
    let EdgeShape::Curve { curve, .. } = &edge.geometry().shape else {
        return Err(DeleteUnsupported::Junction { vertex }.into());
    };
    Ok(Carry {
        run,
        after,
        vertex,
        seam,
        curve: curve.clone(),
    })
}

/// The cause of a junction refused at `v`: the first carried seam's vertex where one came
/// before it (the vertex main refused at).
fn junction_at(carried: &[Carry], v: VertexId) -> LocalError {
    DeleteUnsupported::Junction {
        vertex: carried.first().map_or(v, |c| c.vertex),
    }
    .into()
}

/// A collapse's new edge, cut at the seams carried onto it.
struct NewEdge {
    curve: Curve,
    cuts: Vec<Cut>,
    /// The run it replaces forwards and the one it replaces reversed.
    runs: [usize; 2],
}

impl NewEdge {
    /// Puts the edge's pieces into `plan`, in place of its two runs' bounds (whose edits are
    /// there already); the box they add. The forward run takes the pieces in order, the
    /// reversed one backwards, each where its bound stood.
    fn write(&self, runs: &[Run], plan: &mut Plan) -> Result<Extent3d, LocalError> {
        let base = plan.edges.len();
        for cut in &self.cuts {
            plan.edges.push((self.curve.clone(), cut.ivl, cut.ends));
        }
        let mut put = |run: usize, at: usize, j: usize, sense: Sense| -> Result<(), LocalError> {
            let r = nth(runs, run)?;
            let b = nth(&r.bounds, at)?;
            plan.edits
                .get_mut(&(r.face, b.lp))
                .ok_or(LocalDefect::Boundary)?
                .new
                .entry(b.pos)
                .or_default()
                .push((Ins::New(base + j), sense));
            Ok(())
        };
        for (j, cut) in self.cuts.iter().enumerate() {
            put(self.runs[0], cut.at[0], j, Sense::Forward)?;
        }
        for (j, cut) in self.cuts.iter().enumerate().rev() {
            put(self.runs[1], cut.at[1], j, Sense::Reversed)?;
        }
        let mut patch: Option<Extent3d> = None;
        for cut in &self.cuts {
            let b = enclose(&self.curve, cut.ivl.min(), cut.ivl.max())?;
            patch = Some(patch.map_or(b, |p| p.union(b)));
        }
        patch.ok_or_else(|| LocalDefect::Boundary.into())
    }
}

/// One piece of a new edge, from its start to its end along the curve, and the bound (by
/// index in each of the two runs) whose place it takes.
struct Cut {
    ivl: Extent1d,
    ends: [VertexId; 2],
    at: [usize; 2],
}

/// The arc of `c` from `from` to `to` (either sense of `c`) that holds every point of
/// `through` inside it.
fn arc_through(
    work: &mut Work<'_, '_>,
    c: &Curve,
    from: Point3,
    to: Point3,
    through: &[Point3],
) -> Result<Option<(Curve, Extent1d)>, LocalError> {
    for cand in [c.clone(), c.reversed()] {
        let Some(ivl) = span_of(work, &cand, from, to)? else {
            continue;
        };
        let mut inside = true;
        for &q in through {
            let t = within(&cand, ivl.min(), work.foot_on(&cand, q)?.foot().at);
            inside &= t > ivl.min() && t < ivl.max();
        }
        if inside {
            return Ok(Some((cand, ivl)));
        }
    }
    Ok(None)
}

/// The interval of `c` from `from` to `to`, a closed curve's taken onwards from `from`.
fn span_of(
    work: &mut Work<'_, '_>,
    c: &Curve,
    from: Point3,
    to: Point3,
) -> Result<Option<Extent1d>, LocalError> {
    let t0 = work.foot_on(c, from)?.foot().at;
    let mut t1 = work.foot_on(c, to)?.foot().at;
    if let Some(per) = c.domain().period() {
        while t1 <= t0 {
            t1 += per;
        }
        while t1 > t0 + per {
            t1 -= per;
        }
    }
    Ok(if t1 > t0 { Extent1d::new(t0, t1) } else { None })
}

/// `t` taken into the period of `c` from `t0`.
fn within(c: &Curve, t0: f64, t: f64) -> f64 {
    let Some(per) = c.domain().period() else {
        return t;
    };
    let mut t = t;
    while t < t0 {
        t += per;
    }
    while t >= t0 + per {
        t -= per;
    }
    t
}

/// The new edge `ivl` of `curve` from `ends[0]` to `ends[1]` cut at the carried seams' new
/// points, each piece with the bound of each run whose place it takes: run `runs[0]` runs
/// along the curve, `runs[1]` against it. `None` when a run's seams come in the wrong order.
fn cut_at(
    work: &mut Work<'_, '_>,
    curve: &Curve,
    ivl: Extent1d,
    lifted: &[(Point3, &Carry)],
    ends: [VertexId; 2],
    runs: [usize; 2],
) -> Result<Option<Vec<Cut>>, LocalError> {
    let mut at: Vec<(f64, &Carry)> = Vec::with_capacity(lifted.len());
    for (q, c) in lifted {
        at.push((
            within(curve, ivl.min(), work.foot_on(curve, *q)?.foot().at),
            c,
        ));
    }
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Each run's seams in its own order: along the curve for the first, against it for the
    // second.
    for (k, &r) in runs.iter().enumerate() {
        let mine = at.iter().filter(|(_, c)| c.run == r).map(|(_, c)| c.after);
        let ordered = if k == 0 {
            mine.is_sorted_by(|a, b| a < b)
        } else {
            mine.is_sorted_by(|a, b| a > b)
        };
        if !ordered {
            return Ok(None);
        }
    }
    let mut stops: Vec<(f64, VertexId)> = vec![(ivl.min(), ends[0])];
    stops.extend(at.iter().map(|(t, c)| (*t, c.vertex)));
    stops.push((ivl.max(), ends[1]));
    let mut cuts = Vec::with_capacity(stops.len() - 1);
    for (j, w) in stops.windows(2).enumerate() {
        let (Some(&(a, va)), Some(&(b, vb))) = (w.first(), w.get(1)) else {
            return Err(LocalDefect::Boundary.into());
        };
        let Some(piece) = Extent1d::new(a, b).filter(|_| b > a) else {
            return Ok(None);
        };
        // The bound a piece takes the place of: past the run's last seam before it, which
        // is the nearest one behind it along the curve for the first run, ahead for the second.
        let (behind, ahead) = at.split_at(j);
        let past = |c: Option<&(f64, &Carry)>| c.map_or(0, |(_, c)| c.after + 1);
        let fwd = past(behind.iter().rfind(|(_, c)| c.run == runs[0]));
        let rev = past(ahead.iter().find(|(_, c)| c.run == runs[1]));
        cuts.push(Cut {
            ivl: piece,
            ends: [va, vb],
            at: [fwd, rev],
        });
    }
    Ok(Some(cuts))
}

/// The first gap edge of a run (named by causes about its face pair).
fn gap_edge(body: &Brep, r: &Run) -> Result<EdgeId, LocalError> {
    let b = *nth(&r.bounds, 0)?;
    body.face(b.face)
        .and_then(|f| f.record().loops.get(b.lp))
        .and_then(|l| l.uses.get(b.pos))
        .map(|u| u.edge)
        .ok_or_else(|| LocalDefect::Boundary.into())
}

/// Edges' new curves and intervals, by edge.
type Extended = BTreeMap<EdgeId, (Curve, Extent1d)>;

/// The spokes' new intervals with their junctions moved, `None` when one would run
/// backwards or shrink to a point. `prior` holds the places earlier closures gave, so a spoke
/// between two gaps takes both its new ends.
fn extend(
    work: &mut Work<'_, '_>,
    spokes: &[(EdgeId, Curve)],
    moved: &BTreeMap<VertexId, Point3>,
    prior: &BTreeMap<VertexId, Point3>,
) -> Result<Option<Extended>, LocalError> {
    let mut all = prior.clone();
    all.extend(moved.iter().map(|(v, p)| (*v, *p)));
    let mut out = BTreeMap::new();
    for (e, curve) in spokes {
        let body = work.body;
        let edge = body.edge(*e).ok_or_else(|| absent((*e).into()))?;
        // A spoke given a curve other than its own (a NURBS spoke run on, [`run_on`]) runs
        // on that one.
        let given = match &edge.geometry().shape {
            EdgeShape::Curve { curve: own, .. } if own != curve => {
                Some(NewCurve::Given(curve.clone()))
            }
            _ => None,
        };
        match work.edge(*e, given.as_ref(), &all) {
            Ok(ci) => {
                out.insert(*e, ci);
            }
            Err(LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
                ..
            }))) => return Ok(None),
            Err(e) => return Err(e),
        }
    }
    Ok(Some(out))
}

/// The middle of edge `e`'s curve.
fn edge_middle(body: &Brep, e: EdgeId) -> Result<Point3, LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    match &edge.geometry().shape {
        EdgeShape::Curve { curve, interval } => Ok(curve.point(interval.mid())),
        EdgeShape::Collapsed => Err(LocalDefect::Boundary.into()),
    }
}

/// The arc of `c` from `from` to `to` (either sense of `c`) whose middle is nearest `near`.
fn arc(
    work: &mut Work<'_, '_>,
    c: &Curve,
    from: Point3,
    to: Point3,
    near: Point3,
) -> Result<Option<(Curve, Extent1d)>, LocalError> {
    let mut best: Option<(f64, Curve, Extent1d)> = None;
    for cand in [c.clone(), c.reversed()] {
        let Some(ivl) = span_of(work, &cand, from, to)? else {
            continue;
        };
        let d = cand.point(ivl.mid()).distance(near);
        if best.as_ref().is_none_or(|(bd, ..)| d < *bd) {
            best = Some((d, cand, ivl));
        }
    }
    Ok(best.map(|(_, c, i)| (c, i)))
}

/// What a spoke gains on `curve` running `new` past its `old` run, at either end: each part's
/// parameters and box. A growth within the tolerance adds nothing: an end that stays, its
/// parameter read back a rounding past the old one, would otherwise stretch a box to that far
/// end (and count as growth against a reach).
fn growth(
    work: &Work<'_, '_>,
    curve: &Curve,
    new: Extent1d,
    old: Extent1d,
) -> Result<Vec<(f64, f64, Extent3d)>, LocalError> {
    let mut out = Vec::new();
    for (lo, hi) in [(new.min(), old.min()), (old.max(), new.max())] {
        if lo < hi {
            let part = enclose(curve, lo, hi)?;
            if part.max_length() > work.tol {
                out.push((lo, hi, part));
            }
        }
    }
    Ok(out)
}

fn enclose(c: &Curve, a: f64, b: f64) -> Result<Extent3d, LocalError> {
    let p = c.enclose_over(a, b);
    Ok(Extent3d::from_intervals(span(p.x)?, span(p.y)?, span(p.z)?))
}

/// LO3's causes that name a face pair said as the deletion's own.
fn lift(e: LocalError) -> LocalError {
    match e {
        LocalError::Unsupported(LocalCause::Replace(u)) => match u {
            ReplaceUnsupported::TangentMeet { edge } => {
                DeleteUnsupported::TangentMeet { edge }.into()
            }
            ReplaceUnsupported::NonManifold { edge } => {
                DeleteUnsupported::NonManifold { edge }.into()
            }
            other => LocalError::Unsupported(LocalCause::Replace(other)),
        },
        other => other,
    }
}

/// Builds the plan in one draft.
fn apply(
    body: &Brep,
    gone: &BTreeSet<FaceId>,
    plan: &Plan,
    cx: &mut Cx<'_>,
) -> Result<(Brep, scx_brep::Changes, Vec<Raise>), LocalError> {
    let mut draft = body.edit();
    // New edges first, so the loops can use them.
    let mut new_ids = Vec::new();
    let mut fresh_ends: BTreeMap<(usize, usize), VertexId> = BTreeMap::new();
    for (p, uses) in &plan.fresh {
        let v = draft
            .add_vertex(VertexRecord::new(*p))
            .map_err(LocalDefect::Full)?;
        for &u in uses {
            fresh_ends.insert(u, v);
        }
    }
    for (idx, (curve, interval, ends)) in plan.edges.iter().enumerate() {
        let mut ends = ends.map(|v| *plan.merges.get(&v).unwrap_or(&v));
        for (slot, end) in ends.iter_mut().enumerate() {
            if let Some(v) = fresh_ends.get(&(idx, slot)) {
                *end = *v;
            }
        }
        let id = draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval: *interval,
                },
                ends,
            ))
            .map_err(LocalDefect::Full)?;
        new_ids.push(id);
    }
    for (face, lps) in &plan.drops {
        draft
            .edit_face(*face, |r| {
                for &lp in lps.iter().rev() {
                    if lp < r.loops.len() {
                        r.loops.remove(lp);
                    }
                }
            })
            .ok_or_else(|| absent((*face).into()))?;
    }
    let mut by_face: BTreeMap<FaceId, Vec<(usize, &LoopEdit)>> = BTreeMap::new();
    for ((f, lp), ed) in &plan.edits {
        by_face.entry(*f).or_default().push((*lp, ed));
    }
    for (face, eds) in &by_face {
        // The edits run the way out; a face with its material in front takes each run of
        // new uses backwards and reversed. Each run stands for a block of uses taken out
        // around its position, so it lands in place either way.
        let flip = out_reversed(body, *face)?;
        draft
            .edit_face(*face, |r| {
                for (lp, ed) in eds {
                    let Some(l) = r.loops.get_mut(*lp) else {
                        continue;
                    };
                    let old = std::mem::take(&mut l.uses);
                    for (pos, u) in old.into_iter().enumerate() {
                        let mut run: Vec<(Ins, Sense)> =
                            ed.new.get(&pos).into_iter().flatten().copied().collect();
                        if flip {
                            run.reverse();
                            for (_, sense) in &mut run {
                                *sense = sense.reversed();
                            }
                        }
                        for (ins, sense) in run {
                            let e = match ins {
                                Ins::New(idx) => new_ids.get(idx).copied(),
                                Ins::Old(e) => Some(e),
                            };
                            if let Some(e) = e {
                                l.uses
                                    .push(EdgeUse::new(e, sense, UseGeom::Point(Point2::ORIGIN)));
                            }
                        }
                        if !ed.out.contains(&pos) {
                            l.uses.push(u);
                        }
                    }
                }
            })
            .ok_or_else(|| absent((*face).into()))?;
    }
    for NewLoop { face, first, uses } in &plan.loops {
        let mut run = uses.clone();
        if out_reversed(body, *face)? {
            run.reverse();
            for (_, sense) in &mut run {
                *sense = sense.reversed();
            }
        }
        let mut lp = Vec::with_capacity(run.len());
        for (idx, sense) in run {
            let e = *nth(&new_ids, idx)?;
            lp.push(EdgeUse::new(e, sense, UseGeom::Point(Point2::ORIGIN)));
        }
        draft
            .edit_face(*face, |r| {
                let at = if *first { 0 } else { r.loops.len() };
                r.loops.insert(at, LoopRecord::new(lp));
            })
            .ok_or_else(|| absent((*face).into()))?;
    }
    for (e, (curve, interval)) in &plan.spokes {
        let geom = draft.edge_mut(*e).ok_or_else(|| absent((*e).into()))?;
        geom.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        geom.ends = geom.ends.map(|v| *plan.merges.get(&v).unwrap_or(&v));
        geom.accuracy = None;
    }
    for (absorbed, survivor) in &plan.merges {
        draft
            .merge_vertex(*absorbed, *survivor)
            .ok_or_else(|| absent((*absorbed).into()))?;
    }
    for (v, p) in &plan.points {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        rec.point = *p;
        rec.accuracy = None;
    }
    // The deleted faces, their edges and the vertices left on no edge.
    let mut edges = BTreeSet::new();
    for &g in gone {
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        edges.extend(face.uses().map(|u| u.record().edge));
    }
    let mut kept_ends = BTreeSet::new();
    // A cap's edges stay, as they are (protected from the heal).
    let capped = plan
        .caps
        .iter()
        .flat_map(|c| c.uses.iter().map(|(e, _)| *e));
    for e in plan.kept.iter().copied().chain(capped) {
        edges.remove(&e);
        kept_ends.extend(body.edge(e).ok_or_else(|| absent(e.into()))?.ends());
    }
    let mut vertices = BTreeSet::new();
    for &e in &edges {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        for v in edge.ends() {
            let alone = !kept_ends.contains(&v)
                && body
                    .vertex(v)
                    .is_some_and(|x| x.edges().all(|o| edges.contains(&o.id())));
            if alone && !plan.merges.contains_key(&v) && !plan.points.contains_key(&v) {
                vertices.insert(v);
            }
        }
    }
    for &g in gone {
        draft.remove_face(g);
    }
    for &e in &edges {
        draft.remove_edge(e);
    }
    for &v in &vertices {
        draft.remove_vertex(v);
    }
    let mut caps = Vec::with_capacity(plan.caps.len());
    for cap in &plan.caps {
        let lp = cap
            .uses
            .iter()
            .map(|&(e, sense)| EdgeUse::new(e, sense, UseGeom::Point(Point2::ORIGIN)))
            .collect();
        let rec = FaceRecord::new(
            Surface::Plane(Plane::new(cap.frame)),
            cap.sides,
            vec![LoopRecord::new(lp)],
        );
        caps.push((draft.add_face(rec).map_err(LocalDefect::Full)?, cap));
    }
    // Fused groups: each face takes its group's least face's surface (one set, exactly), so
    // the heal's merge on equal surfaces joins them across the kept edges.
    let mut root: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    let find = |root: &BTreeMap<FaceId, FaceId>, mut f: FaceId| {
        while let Some(&r) = root.get(&f) {
            f = r;
        }
        f
    };
    for &(a, b) in &plan.fuse {
        let (ra, rb) = (find(&root, a), find(&root, b));
        if ra != rb {
            root.insert(ra.max(rb), ra.min(rb));
        }
    }
    let mut touched = plan.touched.clone();
    for (&f, x) in &plan.wide {
        draft
            .edit_face(f, |rec| rec.surface = x.clone())
            .ok_or_else(|| absent(f.into()))?;
    }
    for &f in root.keys() {
        let r = find(&root, f);
        let surface = body
            .face(r)
            .ok_or_else(|| absent(r.into()))?
            .surface()
            .clone();
        draft
            .edit_face(f, |rec| rec.surface = surface)
            .ok_or_else(|| absent(f.into()))?;
        touched.insert(f);
    }
    // A face on a NURBS surface, or with a NURBS edge, has pcurves with no closed form: they
    // are fitted (FT6), as the face replacement's are. Every other face's are exact.
    let mut raised = Vec::new();
    let mut budget = cx.budget();
    for &f in &touched {
        pcurves(&mut draft, f, plan, cx, &mut budget, &mut raised)?;
    }
    // A cap's loop runs counter-clockwise about the way out (its uses are the deleted face's
    // read the way out), so its region is bounded about that normal: a loop that bounds a
    // hole about the plane's normal turns the plane over.
    for (f, cap) in caps {
        pcurves(&mut draft, f, plan, cx, &mut budget, &mut raised)?;
        let rec = draft.face(f).ok_or_else(|| absent(f.into()))?.record();
        match rec.is_bounded_region() {
            Some(true) => {}
            Some(false) => {
                let turned = Surface::Plane(Plane::new(cap.frame.half_turn_about_x()));
                draft
                    .edit_face(f, |r| r.surface = turned)
                    .ok_or_else(|| absent(f.into()))?;
                pcurves(&mut draft, f, plan, cx, &mut budget, &mut raised)?;
            }
            None => return Err(DeleteUnsupported::LoopSense { face: cap.of }.into()),
        }
    }
    // A continued face whose uses stay on its own surface's domain keeps that surface: the
    // continued one is the same there, bit for bit, so the pcurves hold on it.
    for &f in plan.wide.keys() {
        let own = body
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .surface()
            .clone();
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        if uses_within(&rec.loops, &own) {
            rec.surface = own;
        }
    }
    let mut open: BTreeSet<EdgeId> = plan.spokes.keys().copied().collect();
    open.extend(new_ids.iter().copied());
    open.extend(plan.kept.iter().copied());
    open.extend(plan.open.iter().copied());
    let protected: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !open.contains(e) && !edges.contains(e))
        .collect();
    draft
        .heal(&protected, cx.doc)
        .map_err(LocalDefect::Absent)?;
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok((made, changes, raised))
}

/// Writes face `f`'s pcurves: fitted where [`fitted`] says, else exact.
fn pcurves(
    draft: &mut Draft,
    f: FaceId,
    plan: &Plan,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    raised: &mut Vec<Raise>,
) -> Result<(), LocalError> {
    if fitted(draft, f, plan) {
        let fit = draft
            .write_pcurves_fitting(f, cx.doc, budget, cx.stop)
            .map_err(|e| match cx.stop.check() {
                Err(_) => LocalError::Stopped,
                Ok(()) => LocalDefect::Pcurves(e).into(),
            })?;
        raised.extend(fit.into_iter().filter_map(|u| u.raise));
    } else {
        draft
            .write_pcurves(f, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    Ok(())
}

/// Whether face `f` of `draft` needs the fitting pcurve writer: its surface is not analytic
/// (a NURBS neighbour, continued or not), or one of its edges is a NURBS curve.
fn fitted(draft: &Draft, f: FaceId, plan: &Plan) -> bool {
    let Some(face) = draft.face(f) else {
        return false;
    };
    if plan.wide.contains_key(&f) || !is_analytic(face.surface()) {
        return true;
    }
    face.uses().any(|u| {
        draft.edge(u.record().edge).is_some_and(|e| {
            matches!(
                &e.geometry().shape,
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        })
    })
}

/// The pin's fillet removal intersects its neighbours with their surfaces evaluated out of
/// bounds over their domains grown by twice their size each way
/// (`FilletRemoval::find_side_edge_extensions`, `expand_relative(2.0)`), and grows a face
/// past its domain by its boundary spans (`grow_face`, `ExpandBoundarySpan`). A NURBS
/// neighbour `f` is so continued here, by its end pieces' own polynomials
/// ([`scx_surface::extend`], exact), into [`Work::wide`]. A continuation refused (a weight
/// that would not stay positive) leaves the surface as it is, cut over its own domain.
fn continue_nurbs(work: &mut Work<'_, '_>, f: FaceId) -> Result<(), LocalError> {
    /// The pin's growth of a neighbour's domain, in its own sizes each way.
    const PIN_GROWTH: f64 = 2.0;
    if work.wide.contains_key(&f) {
        return Ok(());
    }
    let s = work.body.face(f).ok_or_else(|| absent(f.into()))?.surface();
    let Surface::Nurbs(n) = s else {
        return Ok(());
    };
    let d = n.domain();
    let grow = |e: Extent1d| {
        Extent1d::new(
            e.min() - PIN_GROWTH * e.length(),
            e.max() + PIN_GROWTH * e.length(),
        )
    };
    let (Some(u), Some(v)) = (grow(d.x_interval()), grow(d.y_interval())) else {
        return Ok(());
    };
    if let Ok(x) = scx_surface::extend(s, Extent2d::from_intervals(u, v)) {
        work.wide.insert(f, x.surface);
    }
    Ok(())
}

/// The `i`th item, a defect when it is not there.
fn nth<T>(v: &[T], i: usize) -> Result<&T, LocalError> {
    v.get(i).ok_or_else(|| LocalDefect::Boundary.into())
}
