// Written for solidcorex. Apache-2.0.
//! The bead along a curved joint, or a straight one beside a curved face (row `LP1a`, the
//! pin's foot blend #15129, `blend::foot_blend`).
//!
//! At each station `t` of the joint (its point `R`, unit tangent `e`) each toe is the point
//! of its face's surface in the plane through `R` square to `e`, at the leg `z` from `R`, on
//! the face's side: Newton on `F1 = (P - R) · e`, `F2 = |P - R|² - z²` in the surface's
//! parameters ([`newton`]), from the point `R + b z` dropped on the surface (`b` the
//! direction into the face there) and then from the previous station's toe. The section at
//! a station is the chord between the toes, or the circular arc of the asked sagitta over
//! it ([`BeadArc`]), as rational rows across.
//!
//! The crown is one net through the stations' rows: each column's homogeneous points
//! interpolated cubic along the joint at the stations ([`net_through_rows`]), checked at
//! the midpoints between the stations against a station solved there (both toes and the
//! section's middle), the stations doubled until it holds to 0.01 mm. Its two sides are the
//! toes' curves. Each side face lies on its face's own surface between the joint, the toe's
//! curve and the rungs at the segment's ends (the surface's section in the station plane, a
//! line on a plane, else a cubic through toes at shares of the leg, checked against the
//! surface). An open joint is capped by plane ends; a closed one is built in four
//! segments, a ring. The body is laid out by [`scx_make::spline_body`] (the pin's one-face
//! construction of a strip, PF110 #25235, is its fitted loops). The toes' curves and the
//! rungs off a plane lie off their faces between the stations: they are recorded sampled to
//! the fit, owed [`Owed::FootNet`]; the pin's certified nets are not ported. The toes are proved over each segment before its stations are solved
//! (row `FB-b`, the [`proof`] module), and every station of the segment solves its feet from
//! the proved pieces ([`Joint::piece_foot`]); a shaped end's zone is proved under its leg law
//! to a quarter of the legs (PF591), its stations nearer the tip searched.
//!
//! The sagitta is read at 32 check stations ([`Joint::check_stations`]): each station's
//! bound, the least of them, as the pin's `sagitta_fit` reads it. Off a straight joint
//! between planes the sagitta is held to the bound's lower end enclosed over each span (the
//! [`bound`] module, the pin's `bound_over`), the stations' least the end it closes on. An arc is made only on
//! supports where that bound keeps it off the surface ([`Joint::arc_unproved`]): a plane the
//! other toe rises off, or the outside of a cylinder, a cone or a sphere.

use std::sync::Arc;

use scx_bodyq::BodyqError;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, EdgeId, Entity, EntityKind, FaceId, FaceSide, UvSide};
use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, SplinePcurve, spline_body};
use scx_num::budget::{Budget, Exhausted};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use crate::bead::{Bead, BeadFaces, Joint as Asked, Material};
use crate::corner::WallCut;
use crate::error::{BeadDefect, BeadError, BeadRefusal, BeadUnsupported};
use crate::run::{self, BeadEnd, BeadRun, BeadSpan, Ramp};
use crate::section::{Crown, Legs};

mod bound;
mod proof;
mod size;

use proof::{LegLaw, SegmentProof, Strip};

/// Newton's steps per toe before it is given up (the pin's `NEWTON_STEPS`).
const NEWTON_STEPS: usize = 40;
/// The fit the crown net and the rungs are built to, mm (the pin's `WELD_FIT_TOLERANCE`):
/// checked at samples, not proved.
pub(crate) const FIT: f64 = 0.01;
/// Doublings of the net's stations before it is given up (the pin's `REFINEMENTS`).
const REFINEMENTS: usize = 9;
/// The segments a closed joint's ring is built in, each face under a turn.
const CLOSED_SEGMENTS: usize = 4;
/// A rung's first toes, doubled up to [`RUNG_POINTS_CAP`].
const RUNG_POINTS: usize = 4;
/// A rung's most toes.
const RUNG_POINTS_CAP: usize = 64;
/// The check stations the sagitta and the toes are read at, at least.
const CHECK_STATIONS: usize = 32;
/// The stations the inside corner is read at: `i / 10` of the joint, `i` 1 to 9.
const CORNER_STATIONS: usize = 10;

/// One of the joint's faces as the toes read it.
#[derive(Clone)]
struct Support<'a> {
    /// The part the face is of.
    body: &'a Brep,
    face: FaceId,
    surface: &'a Surface,
    domain: UvDomain,
    /// `+1` where the face lies on the left of the joint's direction about the surface's
    /// natural normal (`n × e` points into it), else `-1`.
    side: f64,
    /// The face's material is on its surface's front (the natural normal's) side.
    solid_front: bool,
    /// The leg on it, mm.
    leg: f64,
    /// The exact NURBS form the feet's proof encloses it through, where it has one there
    /// ([`proof::nurbs_form`]: a sphere or a torus).
    form: Option<Arc<NurbsSurface<3>>>,
}

/// The joint read from the edge.
#[derive(Clone)]
struct Joint<'a> {
    /// The joint's edge; `None` for a joint between two faces ([`bead_between`]).
    edge: Option<EdgeId>,
    curve: &'a Curve,
    lo: f64,
    hi: f64,
    /// The edge starts and ends at one vertex over its whole curve: a ring.
    closed: bool,
    supports: [Support<'a>; 2],
    /// The interval's ends and the curve's knots between them.
    breaks: Vec<f64>,
    /// The spans the bead runs over, as the joint's parameters ([`Plan::within`]): a
    /// refusal's size is searched over them ([`Joint::segments`]).
    within: Vec<[f64; 2]>,
    /// The blocks a neighbour's wall cuts from the bead afterwards at an inside corner: a
    /// toe inside one counts as on its face ([`Joint::excused`]).
    cuts: Vec<WallCut>,
    /// The proof the fitted edges owe.
    owed: Owed,
}

/// How a straight joint between two planes came to the toes ([`crate::bead`]: the planar
/// section is read first, and a bead with spans or shaped ends is built here).
pub(crate) enum Planar {
    /// Any other joint, or legs leaving the planar section's toe obtuse: the sagitta is read
    /// at the check stations.
    No,
    /// The planar section's sagitta is below its closed-form bound: it is not read again.
    Fits,
    /// The planar section's sagitta is past its bound: this refusal, unless at its fit a span
    /// is too short for its shaped ends ([`Joint::ends_at_fit`]).
    Refused(BeadError),
}

/// Where the bead runs along the joint and how each span ends.
struct Plan {
    /// The spans as the joint's parameters, in order.
    within: Vec<[f64; 2]>,
    /// The shapes at each span's start and end.
    ends: [BeadEnd; 2],
}

/// A piece of a span the bead is built in, over `[a, b]` of the joint: a shaped end's zone
/// with its leg law, or a piece at the whole legs.
#[derive(Debug, Clone, Copy)]
struct Piece {
    a: f64,
    b: f64,
    ramp: Option<Ramp>,
}

impl Piece {
    /// Whether the bead ends at its start (`at_end` false) or its end in a tip.
    fn tip(&self, at_end: bool) -> bool {
        self.ramp.is_some_and(|r| {
            if at_end {
                r.tip > r.full
            } else {
                r.tip < r.full
            }
        })
    }
}

/// A piece as built: the cuts at its start and end (indices into the build's cuts) and its
/// proof, a piece at the whole legs' (index into the build's proofs).
struct Seg {
    piece: Piece,
    near: usize,
    far: usize,
    proof: Option<usize>,
}

/// A station: the joint's point and unit tangent at `t`, each toe and its surface
/// parameters, and the joint's point's parameters on each surface.
#[derive(Debug, Clone, Copy)]
struct Station {
    root: Point3,
    tangent: Vec3,
    feet: [Point3; 2],
    uv: [Point2; 2],
    root_uv: [Point2; 2],
}

/// Why a toe was not found.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Miss {
    /// The surface has no toe there: Newton reached the other branch, a singular point, or
    /// the surface's rim.
    NoToe,
    /// Newton did not settle.
    NotConverged {
        residual: f64,
        step: f64,
        tolerance: f64,
    },
    /// The joint's point did not place on the surface, or its normal is not defined there.
    Stage,
    /// Solved from a proved piece ([`Joint::piece_foot`]): no piece covers the station, or
    /// the foot found is not the one the proof holds.
    NotProved,
}

/// Newton's end.
enum Newton {
    Found(Point3, Point2),
    WrongSide,
    Singular,
    NotConverged {
        residual: f64,
        step: f64,
        uv: Point2,
    },
}

/// A station's section as homogeneous rows across: the chord's two toes, or the arc's five
/// rows, `[x w, y w, z w, w]`.
type Row = Vec<[f64; 4]>;

/// The circular arc over a station's chord ([`foot`](self) module), in the station's plane.
struct BeadArc {
    centre: Point3,
    radius: f64,
    x: Vec3,
    y: Vec3,
    turn: f64,
}

impl BeadArc {
    /// The arc from `f1` to `f2` at `sagitta` (signed, positive convex), bulging along
    /// `convex` for a positive one, in the plane square to `along`; `None` for toes that
    /// meet or a `convex` along the chord or the edge.
    fn new(f1: Point3, f2: Point3, along: Vec3, convex: Vec3, sagitta: f64) -> Option<Self> {
        let chord = f2 - f1;
        let c_len = chord.length();
        let h = sagitta.abs();
        if !(c_len > 0.0 && h > 0.0) {
            return None;
        }
        let radius = (0.25 * c_len * c_len + h * h) / (2.0 * h);
        let turn = 4.0 * fmath::atan(2.0 * h / c_len);
        let c = chord.normalized()?.as_vec();
        let n = along.normalized()?.as_vec();
        let side = convex - c * convex.dot(c) - n * convex.dot(n);
        let toward = side.normalized()?.as_vec();
        let apex = f1 + chord * 0.5 + toward * sagitta;
        let centre = apex - toward * (sagitta.signum() * radius);
        let x = (f1 - centre).normalized()?.as_vec();
        let to_apex = apex - centre;
        let y = (to_apex - x * to_apex.dot(x)).normalized()?.as_vec();
        (radius.is_finite() && turn.is_finite()).then_some(Self {
            centre,
            radius,
            x,
            y,
            turn,
        })
    }

    fn point(&self, t: f64) -> Point3 {
        let (s, c) = fmath::sin_cos(t);
        self.centre + self.x * (self.radius * c) + self.y * (self.radius * s)
    }

    /// Two rational quadratic pieces, toe to apex to toe: `[toe, corner, apex, corner, toe]`
    /// with weights `[1, w, 1, w, 1]`, `w = cos(turn / 4)`.
    fn rows(&self) -> Row {
        let half = 0.5 * self.turn;
        let w = fmath::cos(0.5 * half);
        let corner = |t: f64| {
            let (s, c) = fmath::sin_cos(t);
            self.centre + (self.x * c + self.y * s) * (self.radius / w)
        };
        let h = |p: Point3, w: f64| [p.x * w, p.y * w, p.z * w, w];
        vec![
            h(self.point(0.0), 1.0),
            h(corner(0.5 * half), w),
            h(self.point(half), 1.0),
            h(corner(1.5 * half), w),
            h(self.point(self.turn), 1.0),
        ]
    }

    /// The arc as an exact circle from the first toe, over `[0, turn]`.
    fn curve(&self) -> Option<Curve> {
        let frame = Frame::new(self.centre, self.x.cross(self.y), self.x)?;
        Circle::new(frame, Length::from_mm(self.radius), Sense::Forward)
            .ok()
            .map(Curve::Circle)
    }
}

/// A bead's end where it meets others at a corner ([`crate::corner`]): the joint's point
/// there and its unit direction away from it, the toes, each support's unit natural normal
/// at the point, the faces, which supports are planes, the joint's length and the end's
/// section rows (homogeneous, from the first support's toe to the second's).
pub(crate) struct EndReading {
    pub root: Point3,
    pub away: Vec3,
    pub feet: [Point3; 2],
    pub root_normals: [Vec3; 2],
    pub faces: [FaceId; 2],
    pub planar: [bool; 2],
    pub length: f64,
    pub rows: Vec<[f64; 4]>,
}

/// The end of the bead along `asked.edge` of `body` at its start or end, at `crown`
/// ([`Joint::end_reading`]); legs not two distances are [`BeadUnsupported::CurvedJoint`].
pub(crate) fn end_of_edge(
    body: &Brep,
    asked: Asked,
    chain: &[EdgeId],
    crown: Crown,
    at_start: bool,
    cx: &Cx<'_>,
) -> Result<EndReading, BeadError> {
    let mut budget = cx.budget();
    let Legs::Distances(legs) = asked.legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::CurvedJoint {
            edge: asked.edge,
        }));
    };
    let sagitta = legs_and_sagitta(legs, crown, cx.doc.resolution().zone())?;
    Joint::of_edge(body, asked, chain, &mut budget, cx)?.end_reading(
        at_start,
        sagitta,
        &mut budget,
        cx,
    )
}

/// The end of the bead between two faces ([`bead_between`]) at its start or end.
#[allow(clippy::too_many_arguments)]
pub(crate) fn end_of_faces(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    legs: Legs,
    curve: &Curve,
    interval: Extent1d,
    crown: Crown,
    at_start: bool,
    cx: &Cx<'_>,
) -> Result<EndReading, BeadError> {
    let mut budget = cx.budget();
    let Legs::Distances(l) = legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::FacesLegs));
    };
    let sagitta = legs_and_sagitta(l, crown, cx.doc.resolution().zone())?;
    Joint::of_faces(parts, faces, legs, curve, interval, &mut budget, cx)?.end_reading(
        at_start,
        sagitta,
        &mut budget,
        cx,
    )
}

/// The bead along `asked.edge` of `body` where the edge is not a line between two planes
/// ([`crate::bead`] says which errors).
pub(crate) fn bead_along(
    body: &Brep,
    asked: Asked,
    chain: &[EdgeId],
    crown: Crown,
    run: &BeadRun,
    planar: Planar,
    cuts: &[WallCut],
    cx: &Cx<'_>,
) -> Result<Bead, BeadError> {
    let zone = cx.doc.resolution().zone();
    let mut budget = cx.budget();
    let id = asked.edge;
    let Legs::Distances(legs) = asked.legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::CurvedJoint {
            edge: id,
        }));
    };
    let sagitta = legs_and_sagitta(legs, crown, zone)?;
    let mut joint = Joint::of_edge(body, asked, chain, &mut budget, cx)?;
    joint.cuts = cuts.to_vec();
    let plan = joint.plan(run);
    joint.within.clone_from(&plan.within);
    let read = !matches!(planar, Planar::Fits);
    match planar {
        Planar::Refused(e) => return Err(joint.ends_at_fit(e, sagitta, &plan, &mut budget, cx)),
        Planar::No => joint.inside_corner(id, &mut budget, cx)?,
        // the planar bead read the corner
        Planar::Fits => {}
    }
    joint
        .check(sagitta, &plan, read, &mut budget, cx)
        .map_err(|e| joint.ends_at_fit(e, sagitta, &plan, &mut budget, cx))?;
    cx.stop.check()?;
    joint.build(sagitta, &plan, &mut budget, cx)
}

impl<'a> Joint<'a> {
    /// The joint along `asked.edge` of `body` over `chain` ([`crate::bead::reach`], its
    /// first edge `asked.edge`), its legs two distances (else
    /// [`BeadUnsupported::CurvedJoint`]), the first along `asked.along`.
    fn of_edge(
        body: &'a Brep,
        asked: Asked,
        chain: &[EdgeId],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, BeadError> {
        let refused = |r| BeadError::Refused(r);
        let id = asked.edge;
        let edge = body
            .edge(id)
            .ok_or_else(|| refused(BeadRefusal::NoEdge { edge: id }))?;
        let Some((curve, interval, closed)) = crate::bead::reach(body, chain) else {
            return Err(refused(BeadRefusal::NotTwoFaces { edge: id }));
        };
        let Legs::Distances(legs) = asked.legs else {
            return Err(BeadError::Unsupported(BeadUnsupported::CurvedJoint {
                edge: id,
            }));
        };
        let mut supports: Vec<Support<'_>> = Vec::with_capacity(2);
        // whether each is a sheet's face (no material on either side)
        let mut sheet: Vec<bool> = Vec::with_capacity(2);
        for u in edge.uses() {
            budget.charge(1)?;
            let face = u.face();
            if supports.len() == 2 || supports.iter().any(|s| s.face == face.id()) {
                return Err(refused(BeadRefusal::NotTwoFaces { edge: id }));
            }
            // a sheet's face takes its side toward the other face, below
            let (solid_front, open) = match Material::of(face) {
                Material::Front => (true, false),
                Material::Back => (false, false),
                Material::Neither => (false, true),
                Material::Both => return Err(refused(BeadRefusal::NotTwoFaces { edge: id })),
            };
            sheet.push(open);
            let surface = face.surface();
            supports.push(Support {
                body,
                face: face.id(),
                surface,
                domain: surface.domain(),
                // a forward use has its face on its left about the natural normal
                side: u.sense().sign(),
                solid_front,
                leg: 0.0,
                form: proof::nurbs_form(surface),
            });
        }
        let [mut first, mut second] = <[Support<'_>; 2]>::try_from(supports)
            .map_err(|_| refused(BeadRefusal::NotTwoFaces { edge: id }))?;
        if let Ok(open) = <[bool; 2]>::try_from(sheet.as_slice())
            && open.contains(&true)
        {
            let t = 0.5 * (interval.min() + interval.max());
            sheet_sides([&mut first, &mut second], open, (curve, t), id, budget, cx)?;
        }
        if let Some(f) = asked.along {
            if f == second.face {
                core::mem::swap(&mut first, &mut second);
            } else if f != first.face {
                return Err(refused(BeadRefusal::AlongNotOnEdge { face: f }));
            }
        }
        let [l1, l2] = legs;
        first.leg = l1.mm();
        second.leg = l2.mm();
        let (lo, hi) = (interval.min(), interval.max());
        Ok(Joint {
            edge: Some(id),
            curve,
            lo,
            hi,
            closed,
            supports: [first, second],
            breaks: breaks(curve, lo, hi),
            within: vec![[lo, hi]],
            cuts: Vec::new(),
            owed: Owed::FootNet,
        })
    }
}

/// The sides of an edge joint's sheet faces (`open`; the pin's `bead_pair`, #24127): each
/// reads the side whose normal points toward the other face, at the joint's point `at` (its
/// curve and parameter), as [`crate::bead::sheet_side`]; the faces meeting in a tangent edge
/// there are refused as not an inside corner.
fn sheet_sides(
    supports: [&mut Support<'_>; 2],
    open: [bool; 2],
    at: (&Curve, f64),
    edge: EdgeId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), BeadError> {
    let missing = || BeadError::Defect(BeadDefect::Station);
    let j = at.0.jet::<1>(at.1, Approach::Above);
    let [d] = j.d;
    let tangent = d.normalized().ok_or_else(missing)?.as_vec();
    let mut read = [(Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)); 2];
    for (s, r) in supports.iter().zip(&mut read) {
        let uv = dropped(s.surface, j.point, None, budget, cx)?.ok_or_else(missing)?;
        let n = normal_at(s.surface, uv).ok_or_else(missing)?;
        *r = (n, n.cross(tangent) * s.side);
    }
    let [(n1, into1), (n2, into2)] = read;
    for ((s, (n, toward)), open) in supports
        .into_iter()
        .zip([(n1, into2), (n2, into1)])
        .zip(open)
    {
        if open {
            let out = crate::bead::sheet_side(n, toward)
                .ok_or(BeadError::Refused(BeadRefusal::NotInsideCorner { edge }))?;
            s.solid_front = out.dot(n) < 0.0;
        }
    }
    Ok(())
}

/// The stations [`bead_between`] reads the joint's sides and its inside corner at: `i / 10`
/// of the joint, `i` 0 to 10, its ends included (the pin's `of_faces`).
const SIDE_STATIONS: usize = 10;

/// Whether `t` lies in `domain` (any `t` in a periodic or endless direction).
fn in_domain(domain: &ParamDomain, t: f64) -> bool {
    match *domain {
        ParamDomain::Bounded(e) => t >= e.min() && t <= e.max(),
        ParamDomain::AtLeast { from, .. } => t >= from,
        ParamDomain::AtMost { to, .. } => t <= to,
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => t.is_finite(),
    }
}

/// The bead between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]` along `curve` over
/// `interval`, a piece of the line where the two faces meet (the pin's
/// `FootBlend::of_faces`, #15130): a bead between two parts, or two faces of one part that
/// share no edge. The first leg runs along the first face. Both parts are only read.
///
/// Each toe's side is read from its own face at the middle of the joint: the side `s` of
/// `s (n × e)` (`n` the surface's normal, `e` the joint's tangent) along which the face
/// holds the point [`FIT`] from the joint; where it holds both (the joint runs inside it),
/// the side heading to the other face's outer side. Then at 11 stations, the ends included,
/// each face holds its side's step and each toe heads to the other face's outer side past
/// the angle zero (an inside corner). Read at stations, not proved between them: the bead's
/// fitted edges are recorded owed [`Owed::FacesJoint`]. A joint whose ends meet within the
/// resolution's zone is a ring. The joint must lie on each surface within the zone at the
/// stations.
///
/// # Errors
///
/// Refused [`BeadRefusal::OtherDocument`], [`BeadRefusal::SameFace`],
/// [`BeadRefusal::JointCurve`], [`BeadRefusal::NoFace`], [`BeadRefusal::NoOuterSide`],
/// [`BeadRefusal::JointOffFace`], [`BeadRefusal::FacesNotInsideCorner`]; unsupported
/// [`BeadUnsupported::FacesLegs`]; then those of the toes' path, as [`bead_along`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn bead_between(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    legs: Legs,
    curve: &Curve,
    interval: Extent1d,
    crown: Crown,
    run: &BeadRun,
    cuts: &[WallCut],
    cx: &Cx<'_>,
) -> Result<Bead, BeadError> {
    let zone = cx.doc.resolution().zone();
    let mut budget = cx.budget();
    let Legs::Distances(l) = legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::FacesLegs));
    };
    let sagitta = legs_and_sagitta(l, crown, zone)?;
    let mut joint = Joint::of_faces(parts, faces, legs, curve, interval, &mut budget, cx)?;
    joint.cuts = cuts.to_vec();
    let plan = joint.plan(run);
    joint.within.clone_from(&plan.within);
    joint
        .check(sagitta, &plan, true, &mut budget, cx)
        .map_err(|e| joint.ends_at_fit(e, sagitta, &plan, &mut budget, cx))?;
    cx.stop.check()?;
    joint.build(sagitta, &plan, &mut budget, cx)
}

impl<'a> Joint<'a> {
    /// The joint between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]` along `curve`
    /// over `interval`, its sides read ([`bead_between`] says which errors).
    fn of_faces(
        parts: [&'a Brep; 2],
        faces: [FaceId; 2],
        legs: Legs,
        curve: &'a Curve,
        interval: Extent1d,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Self, BeadError> {
        let refused = |r| BeadError::Refused(r);
        let res = cx.doc.resolution();
        if parts.iter().any(|b| b.resolution() != res) {
            return Err(refused(BeadRefusal::OtherDocument));
        }
        let zone = res.zone();
        let [p1, p2] = parts;
        if core::ptr::eq(p1, p2) && faces[0] == faces[1] {
            return Err(refused(BeadRefusal::SameFace { face: faces[0] }));
        }
        let Legs::Distances(legs) = legs else {
            return Err(BeadError::Unsupported(BeadUnsupported::FacesLegs));
        };
        let (lo, hi) = (interval.min(), interval.max());
        let domain = curve.domain();
        let inside = lo.is_finite() && hi.is_finite() && lo < hi;
        if !(inside && in_domain(&domain, lo) && in_domain(&domain, hi)) {
            return Err(refused(BeadRefusal::JointCurve));
        }
        let mut supports: Vec<Support<'_>> = Vec::with_capacity(2);
        for ((body, id), leg) in parts.into_iter().zip(faces).zip(legs) {
            budget.charge(1)?;
            let face = body
                .face(id)
                .ok_or_else(|| refused(BeadRefusal::NoFace { face: id }))?;
            let solid = |side| face.shell(side).region().is_solid();
            let solid_front = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
                (true, false) => true,
                (false, true) => false,
                _ => return Err(refused(BeadRefusal::NoOuterSide { face: id })),
            };
            let surface = face.surface();
            supports.push(Support {
                body,
                face: id,
                surface,
                domain: surface.domain(),
                side: 1.0,
                solid_front,
                leg: leg.mm(),
                form: proof::nurbs_form(surface),
            });
        }
        let [first, second] = <[Support<'_>; 2]>::try_from(supports)
            .map_err(|_| BeadError::Defect(BeadDefect::Station))?;
        let mut joint = Joint {
            edge: None,
            curve,
            lo,
            hi,
            closed: curve.point(lo).distance(curve.point(hi)) <= zone.mm(),
            supports: [first, second],
            breaks: breaks(curve, lo, hi),
            within: vec![[lo, hi]],
            cuts: Vec::new(),
            owed: Owed::FacesJoint,
        };
        joint.read_sides(zone.mm(), budget, cx)?;
        Ok(joint)
    }
}

/// `p` dropped on `surface` near `near`: its parameters, `None` where the search fails.
pub(crate) fn dropped(
    surface: &Surface,
    p: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Point2>, BeadError> {
    use scx_surface::SurfaceError;
    match surface.invert(p, near, None, budget, cx.stop) {
        Ok(inv) => Ok(Some(inv.foot().at)),
        Err(SurfaceError::Exhausted(e)) => Err(BeadError::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(BeadError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The surface's point and first partials at `uv`, all finite.
fn partials(surface: &Surface, uv: Point2) -> Option<(Point3, Vec3, Vec3)> {
    let j = surface.jet::<1>(uv, [Approach::Above; 2]);
    let (p, du, dv) = (j.point().to_point(), j.get(1, 0)?, j.get(0, 1)?);
    (p.is_finite() && du.is_finite() && dv.is_finite()).then_some((p, du, dv))
}

/// The unit natural normal `Su × Sv` at `uv`.
pub(crate) fn normal_at(surface: &Surface, uv: Point2) -> Option<Vec3> {
    let (_, du, dv) = partials(surface, uv)?;
    Some(du.cross(dv).normalized()?.as_vec())
}

/// The toe on `surface` in the plane through `root` square to the unit `tangent`, at `z`
/// from `root`, on the branch along `b`: Newton on `F1 = (P - root) · tangent`,
/// `F2 = |P - root|² - z²` from `uv`.
#[allow(clippy::too_many_arguments)]
fn newton(
    surface: &Surface,
    root: Point3,
    tangent: Vec3,
    b: Vec3,
    z: f64,
    uv: Point2,
    tol: f64,
) -> Newton {
    let mut uv = uv;
    let mut residual = f64::INFINITY;
    let mut step = f64::INFINITY;
    for _ in 0..NEWTON_STEPS {
        let Some((p, du, dv)) = partials(surface, uv) else {
            return Newton::Singular;
        };
        let w = p - root;
        let f1 = w.dot(tangent);
        let f2 = w.dot(w) - z * z;
        residual = f1.abs().max(f2.abs() / z.max(f64::MIN_POSITIVE));
        if f1.abs() <= tol && f2.abs() <= tol * z {
            if w.dot(b) <= 0.0 {
                return Newton::WrongSide;
            }
            return Newton::Found(p, uv);
        }
        let (a11, a12) = (du.dot(tangent), dv.dot(tangent));
        let (a21, a22) = (2.0 * w.dot(du), 2.0 * w.dot(dv));
        let det = a11 * a22 - a12 * a21;
        if det.abs() <= f64::EPSILON * (a11.abs() + a12.abs()) * (a21.abs() + a22.abs()) {
            return Newton::Singular;
        }
        let su = (f1 * a22 - f2 * a12) / det;
        let sv = (a11 * f2 - a21 * f1) / det;
        step = fmath::hypot(su, sv);
        uv = Point2::new(uv.x - su, uv.y - sv);
    }
    Newton::NotConverged { residual, step, uv }
}

/// Whether `uv` is on or past a bounded end of `domain` (within `1e-6` of the direction's
/// span of a bounded one); a periodic or endless direction has no rim.
fn on_rim(domain: &UvDomain, uv: Point2) -> bool {
    let rim = |x: f64, d: &ParamDomain| match d {
        ParamDomain::Bounded(e) => {
            let (lo, hi) = (e.min(), e.max());
            let gap = 1e-6 * (hi - lo);
            (x - lo).abs() <= gap || (x - hi).abs() <= gap || x < lo || x > hi
        }
        ParamDomain::AtLeast { from, .. } => x <= *from,
        ParamDomain::AtMost { to, .. } => x >= *to,
        _ => false,
    };
    rim(uv.x, &domain.u) || rim(uv.y, &domain.v)
}

impl Joint<'_> {
    /// The joint's point and unit tangent at `t`.
    fn root_at(&self, t: f64) -> Option<(Point3, Vec3)> {
        let j = self.curve.jet::<1>(t, Approach::Above);
        let [d] = j.d;
        Some((j.point, d.normalized()?.as_vec()))
    }

    /// Support `i`'s toe at the leg `z`, from the joint's direction into its face and then
    /// from `near`'s toe (its root's parameters and the toe's): the toe, its parameters and
    /// the root's.
    #[allow(clippy::too_many_arguments)]
    fn foot(
        &self,
        i: usize,
        root: Point3,
        tangent: Vec3,
        z: f64,
        near: Option<(Point2, Point2)>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<(Point3, Point2, Point2), Miss>, BeadError> {
        let Some(s) = self.supports.get(i) else {
            return Ok(Err(Miss::Stage));
        };
        let (near_root, near_foot) = (near.map(|n| n.0), near.map(|n| n.1));
        let Some(root_uv) = dropped(s.surface, root, near_root, budget, cx)? else {
            return Ok(Err(Miss::Stage));
        };
        let Some(n) = normal_at(s.surface, root_uv) else {
            return Ok(Err(Miss::Stage));
        };
        let b = n.cross(tangent) * s.side;
        let Some(b) = (b - tangent * b.dot(tangent)).normalized() else {
            return Ok(Err(Miss::Stage));
        };
        let b = b.as_vec();
        // to rounding: the toes are exact at their stations
        let tol = 1e-11 * (1.0 + root.max_dimension() + z);
        let first = dropped(s.surface, root + b * z, Some(root_uv), budget, cx)?;
        let mut miss: Option<Miss> = None;
        for start in [first, near_foot] {
            let Some(uv) = start else {
                miss = miss.or(Some(Miss::Stage));
                continue;
            };
            match newton(s.surface, root, tangent, b, z, uv, tol) {
                Newton::Found(p, w) => return Ok(Ok((p, w, root_uv))),
                Newton::WrongSide | Newton::Singular => miss = Some(Miss::NoToe),
                // stopped on the rim of the surface's domain: it ends within the leg
                Newton::NotConverged { uv, .. } if on_rim(&s.domain, uv) => {
                    miss = Some(Miss::NoToe);
                }
                Newton::NotConverged { residual, step, .. } => {
                    if miss != Some(Miss::NoToe) {
                        miss = Some(Miss::NotConverged {
                            residual,
                            step,
                            tolerance: tol,
                        });
                    }
                }
            }
        }
        Ok(Err(miss.unwrap_or(Miss::Stage)))
    }

    /// The station at `t` with the legs `legs`, or the first side's miss; with `proof`, each
    /// foot solved from its side's proved pieces ([`Joint::piece_foot`]).
    fn try_station(
        &self,
        t: f64,
        legs: [f64; 2],
        near: Option<&Station>,
        proof: Option<&SegmentProof>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<Station, (usize, Miss)>, BeadError> {
        budget.charge(1)?;
        let Some((root, tangent)) = self.root_at(t) else {
            return Ok(Err((0, Miss::Stage)));
        };
        let mut s = Station {
            root,
            tangent,
            feet: [root; 2],
            uv: [Point2::new(0.0, 0.0); 2],
            root_uv: [Point2::new(0.0, 0.0); 2],
        };
        // a station the proof does not reach (a shaped end's zone near its tip) is searched
        let proof = proof.filter(|p| p.within[0] <= t && t <= p.within[1]);
        for (i, &z) in legs.iter().enumerate() {
            let near_root = near.and_then(|n| n.root_uv.get(i).copied());
            let made = if let Some(pieces) = proof.and_then(|p| p.sides.get(i)) {
                self.piece_foot(i, pieces, root, tangent, t, z, near_root, budget, cx)?
            } else {
                let near = near.and_then(|n| Some((*n.root_uv.get(i)?, *n.uv.get(i)?)));
                self.foot(i, root, tangent, z, near, budget, cx)?
            };
            match made {
                Ok((p, w, r)) => {
                    if let (Some(f), Some(u), Some(q)) =
                        (s.feet.get_mut(i), s.uv.get_mut(i), s.root_uv.get_mut(i))
                    {
                        (*f, *u, *q) = (p, w, r);
                    }
                }
                Err(miss) => return Ok(Err((i, miss))),
            }
        }
        Ok(Ok(s))
    }

    /// The station at `t`, a miss refused.
    fn station(
        &self,
        t: f64,
        legs: [f64; 2],
        near: Option<&Station>,
        proof: Option<&SegmentProof>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Station, BeadError> {
        match self.try_station(t, legs, near, proof, budget, cx)? {
            Ok(s) => Ok(s),
            Err((i, miss)) => Err(self.refusal(t, i, legs, miss, budget, cx)?),
        }
    }

    /// The refusal of side `i`'s miss at `t` with the legs `legs` (the pin's `refusal`): a
    /// foot whose solve did not settle is "no toe" where the face's section is proved not to
    /// reach the leg ([`Joint::decided`]), and a toe missing at the joint's own legs names
    /// the leg on that side whose feet are proved ([`Joint::leg_fit`]).
    ///
    /// # Errors
    ///
    /// Budget and stop, met while the size is searched.
    fn refusal(
        &self,
        t: f64,
        i: usize,
        legs: [f64; 2],
        miss: Miss,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        let z = legs.get(i).copied().unwrap_or(0.0);
        let (t, miss) = self.decided(t, i, z, miss, budget, cx)?;
        let face = self.supports.get(i).map(|s| s.face);
        let leg = Length::from_mm(z);
        let at = self.curve.point(t);
        Ok(match (miss, face) {
            (Miss::NoToe, Some(face)) => {
                let fit = self.leg_size(t, i, legs, budget, cx)?;
                BeadError::Refused(BeadRefusal::NoToe { face, leg, at, fit })
            }
            (
                Miss::NotConverged {
                    residual,
                    step,
                    tolerance,
                },
                Some(face),
            ) => BeadError::Unsupported(BeadUnsupported::FootNotConverged {
                face,
                residual,
                step,
                tolerance,
            }),
            (Miss::NotProved, _) => BeadError::Defect(BeadDefect::FootOffProof),
            _ => BeadError::Defect(BeadDefect::Station),
        })
    }

    fn legs(&self) -> [f64; 2] {
        self.supports.each_ref().map(|s| s.leg)
    }

    /// Refuses an outside or tangent edge: at each of the corner stations the second face
    /// rises on the first one's air side.
    fn inside_corner(
        &self,
        edge: EdgeId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let mut near: [Option<Point2>; 2] = [None; 2];
        for i in 1..CORNER_STATIONS {
            let t = self.lo + (self.hi - self.lo) * i as f64 / CORNER_STATIONS as f64;
            let (root, tangent) = self
                .root_at(t)
                .ok_or(BeadError::Defect(BeadDefect::Station))?;
            let mut frames = [(Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)); 2];
            for ((s, f), at) in self.supports.iter().zip(&mut frames).zip(&mut near) {
                let uv = dropped(s.surface, root, *at, budget, cx)?
                    .ok_or(BeadError::Defect(BeadDefect::Station))?;
                *at = Some(uv);
                let n = normal_at(s.surface, uv).ok_or(BeadError::Defect(BeadDefect::Station))?;
                let into = n.cross(tangent) * s.side;
                let out = if s.solid_front { -n } else { n };
                *f = (into, out);
            }
            let [(_, out1), (into2, _)] = frames;
            if out1.dot(into2) <= EFF_ZERO_RAD * into2.length() {
                return Err(BeadError::Refused(BeadRefusal::NotInsideCorner { edge }));
            }
        }
        Ok(())
    }

    /// Support `i`'s reading at `root` (tangent `tangent`): the root's parameters on its
    /// surface, `n × e` there, and the face's outward normal (out of its material); the
    /// joint off the surface by more than `tol` is refused.
    #[allow(clippy::too_many_arguments)]
    fn read_support(
        &self,
        i: usize,
        root: Point3,
        tangent: Vec3,
        near: Option<Point2>,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Point2, Vec3, Vec3), BeadError> {
        let sup = self
            .supports
            .get(i)
            .ok_or(BeadError::Defect(BeadDefect::Station))?;
        let off = || BeadError::Refused(BeadRefusal::JointOffFace { face: sup.face });
        let uv = dropped(sup.surface, root, near, budget, cx)?.ok_or_else(off)?;
        let (p, du, dv) = partials(sup.surface, uv).ok_or_else(off)?;
        if p.distance(root) > tol {
            return Err(off());
        }
        let n = du.cross(dv).normalized().ok_or_else(off)?.as_vec();
        let out = if sup.solid_front { -n } else { n };
        Ok((uv, n.cross(tangent), out))
    }

    /// Whether support `i`'s face holds the point of its surface [`FIT`] from `root` along
    /// `dir` (`uv` the root's parameters there).
    fn holds(
        &self,
        i: usize,
        root: Point3,
        uv: Point2,
        dir: Vec3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let (Some(sup), Some(step)) = (self.supports.get(i), dir.normalized()) else {
            return Ok(false);
        };
        let point = root + step.as_vec() * FIT;
        let Some(q) = dropped(sup.surface, point, Some(uv), budget, cx)? else {
            return Ok(false);
        };
        // the drop stops at the surface's domain: a step past its rim lands back on the rim
        // (on the face's edge, held), so the step must be where it was dropped from
        let Some((p, _, _)) = partials(sup.surface, q) else {
            return Ok(false);
        };
        Ok(p.distance(point) <= 0.5 * FIT && !Self::toe_off_face(sup, q))
    }

    /// Reads each support's side from its face at the joint's middle, then checks at the
    /// side stations that each face holds its side's step and that each toe heads to the
    /// other face's outer side (the pin's `of_faces`, [`bead_between`]).
    fn read_sides(&mut self, tol: f64, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), BeadError> {
        let faces = self.supports.each_ref().map(|s| s.face);
        let off = |i: usize| {
            BeadError::Refused(BeadRefusal::JointOffFace {
                face: faces.get(i).copied().unwrap_or(faces[0]),
            })
        };
        let at = |j: usize| self.lo + (self.hi - self.lo) * j as f64 / SIDE_STATIONS as f64;
        let mid = 0.5 * (self.lo + self.hi);
        let (root, tangent) = self
            .root_at(mid)
            .ok_or(BeadError::Refused(BeadRefusal::JointCurve))?;
        let r1 = self.read_support(0, root, tangent, None, tol, budget, cx)?;
        let r2 = self.read_support(1, root, tangent, None, tol, budget, cx)?;
        let mut sides = [1.0_f64; 2];
        for (i, (side, ((uv, a, _), (_, _, other)))) in
            sides.iter_mut().zip([(r1, r2), (r2, r1)]).enumerate()
        {
            *side = match (
                self.holds(i, root, uv, a, budget, cx)?,
                self.holds(i, root, uv, -a, budget, cx)?,
            ) {
                (true, false) => 1.0,
                (false, true) => -1.0,
                // the joint runs inside the face: the toe heads to the other face's outer side
                (true, true) => {
                    if a.dot(other) < 0.0 {
                        -1.0
                    } else {
                        1.0
                    }
                }
                (false, false) => return Err(off(i)),
            };
        }
        let [mut near1, mut near2] = [Some(r1.0), Some(r2.0)];
        for j in 0..=SIDE_STATIONS {
            cx.stop.check()?;
            let (root, tangent) = self
                .root_at(at(j))
                .ok_or(BeadError::Refused(BeadRefusal::JointCurve))?;
            let r1 = self.read_support(0, root, tangent, near1, tol, budget, cx)?;
            let r2 = self.read_support(1, root, tangent, near2, tol, budget, cx)?;
            (near1, near2) = (Some(r1.0), Some(r2.0));
            for (i, (side, ((uv, a, _), (_, _, other)))) in
                sides.iter().zip([(r1, r2), (r2, r1)]).enumerate()
            {
                let into = a * *side;
                if !self.holds(i, root, uv, into, budget, cx)? {
                    return Err(off(i));
                }
                // the sine of the toe's heading off the other face, out of its material
                let rise = into
                    .normalized()
                    .zip(other.normalized())
                    .map(|(a, m)| a.as_vec().dot(m.as_vec()));
                if !rise.is_some_and(|r| r > EFF_ZERO_RAD) {
                    return Err(BeadError::Refused(BeadRefusal::FacesNotInsideCorner {
                        faces,
                    }));
                }
            }
        }
        for (sup, side) in self.supports.iter_mut().zip(sides) {
            sup.side = side;
        }
        Ok(())
    }

    /// Whether the joint is a line between two planes: the planar bead's, whose sagitta
    /// is read by its own bound ([`crate::bead`]), not a station's.
    fn straight(&self) -> bool {
        matches!(self.curve, Curve::Line(_))
            && self
                .supports
                .iter()
                .all(|s| matches!(s.surface, Surface::Plane(_)))
    }

    /// `run` on this joint: its spans as the joint's parameters, a fraction of the length
    /// placed by arc length from the interval's start.
    fn plan(&self, run: &BeadRun) -> Plan {
        let (lo, hi) = (self.lo, self.hi);
        let spans = run.spans();
        let total = if spans == [BeadSpan::WHOLE] {
            0.0
        } else {
            run::length(self.curve, &self.breaks, lo, hi)
        };
        let at = |f: f64| {
            if f <= 0.0 {
                lo
            } else if f >= 1.0 {
                hi
            } else {
                run::at_length(self.curve, &self.breaks, lo, hi, f * total, total)
            }
        };
        Plan {
            within: spans.iter().map(|s| [at(s.from()), at(s.to())]).collect(),
            ends: run.ends(),
        }
    }

    /// The gap two of the joint's parameters are one within.
    fn gap(&self) -> f64 {
        1e-12 * (1.0 + self.lo.abs().max(self.hi.abs()))
    }

    /// Whether `span` is the whole of a closed joint: a ring, built in
    /// [`CLOSED_SEGMENTS`] segments with no ends.
    fn is_ring(&self, span: [f64; 2]) -> bool {
        let [lo, hi] = span;
        self.closed && (lo - self.lo).abs() <= self.gap() && (hi - self.hi).abs() <= self.gap()
    }

    /// Whether the spans `within` meet across a closed joint's seam: the first starts at
    /// the joint's start and the last ends at its end, the same station. Those two are one
    /// piece of the bead, with no end there; apart, each would end on the same section, as
    /// two spans meeting inside the joint would ([`BeadRun::new`] makes those one).
    fn meets_across_seam(&self, within: &[[f64; 2]]) -> bool {
        match (within.first(), within.last()) {
            (Some(&[from, _]), Some(&[_, to])) => {
                self.closed
                    && within.len() > 1
                    && (from - self.lo).abs() <= self.gap()
                    && (to - self.hi).abs() <= self.gap()
            }
            _ => false,
        }
    }

    /// Span `j`'s end shapes: `plan`'s, square where it meets another across the seam
    /// (`across`).
    fn shapes(plan: &Plan, j: usize, across: bool) -> [BeadEnd; 2] {
        let [start, end] = plan.ends;
        [
            if across && j == 0 {
                BeadEnd::Square
            } else {
                start
            },
            if across && j + 1 == plan.within.len() {
                BeadEnd::Square
            } else {
                end
            },
        ]
    }

    /// How high the whole section at `t` stands from the root (along the direction to the
    /// chord's middle) and how far it reaches from it, closed form: the chord's most at a
    /// toe; the arc's at its ends or where its angle's sine and cosine peak ([`arc_max`]).
    /// The station is searched, not proved: it sets a zone's length, not a bound.
    fn section_size(
        &self,
        t: f64,
        sagitta: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(f64, f64), BeadError> {
        let s = self.station(t, self.legs(), None, None, budget, cx)?;
        let [a, b] = s.feet;
        let mid = a + (b - a) * 0.5;
        let up = (mid - s.root)
            .normalized()
            .ok_or(BeadError::Defect(BeadDefect::Station))?
            .as_vec();
        if sagitta == 0.0 {
            let height = (a - s.root).dot(up).max((b - s.root).dot(up));
            let reach = a.distance(s.root).max(b.distance(s.root));
            return Ok((height.max(0.0), reach));
        }
        let arc = BeadArc::new(a, b, s.tangent, mid - s.root, sagitta)
            .ok_or(BeadError::Defect(BeadDefect::Net))?;
        let (c, r) = (arc.centre - s.root, arc.radius);
        let height = c.dot(up) + r * arc_max(arc.x.dot(up), arc.y.dot(up), arc.turn);
        let reach = c.dot(c) + r * r + 2.0 * r * arc_max(c.dot(arc.x), c.dot(arc.y), arc.turn);
        Ok((height.max(0.0), reach.max(0.0).sqrt()))
    }

    /// An open span's pieces in order: a shaped end's zone at each end that has one (its
    /// length by arc length: the section's height at that end for a taper, its reach for a
    /// round, at the sagitta `sagitta`), and the rest between (the pin's `span_segments`).
    ///
    /// # Errors
    ///
    /// [`BeadRefusal::SpanShort`] where the two zones are longer than the span; those of
    /// the end sections' stations.
    fn span_segments(
        &self,
        sagitta: f64,
        span: [f64; 2],
        shapes: [BeadEnd; 2],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<Piece>, BeadError> {
        let [lo, hi] = span;
        if shapes == [BeadEnd::Square; 2] {
            return Ok(vec![Piece {
                a: lo,
                b: hi,
                ramp: None,
            }]);
        }
        budget.charge(1)?;
        let length = run::length(self.curve, &self.breaks, lo, hi);
        let [start, end] = shapes;
        let mut zones = [0.0_f64; 2];
        for (z, (t, shape)) in zones.iter_mut().zip([(lo, start), (hi, end)]) {
            if shape != BeadEnd::Square {
                let (height, reach) = self.section_size(t, sagitta, budget, cx)?;
                *z = if shape == BeadEnd::Taper {
                    height
                } else {
                    reach
                };
            }
        }
        let [zs, ze] = zones;
        if zs + ze > length * (1.0 + 1e-12) {
            return Err(BeadError::Refused(BeadRefusal::SpanShort {
                length: Length::from_mm(length),
                needs: Length::from_mm(zs + ze),
            }));
        }
        let at = |d: f64| run::at_length(self.curve, &self.breaks, lo, hi, d, length);
        let (m0, m1) = (at(zs), at(length - ze));
        let mut out = Vec::with_capacity(3);
        if start != BeadEnd::Square {
            out.push(Piece {
                a: lo,
                b: m0,
                ramp: Some(Ramp {
                    full: m0,
                    tip: lo,
                    shape: start,
                }),
            });
        }
        if m1 - m0 > 1e-9 * (hi - lo) {
            out.push(Piece {
                a: m0,
                b: m1,
                ramp: None,
            });
        }
        if end != BeadEnd::Square {
            out.push(Piece {
                a: m1,
                b: hi,
                ramp: Some(Ramp {
                    full: m1,
                    tip: hi,
                    shape: end,
                }),
            });
        }
        Ok(out)
    }

    /// The shaped ends' zones of `plan` with the whole legs, flat: a flat section's zone is
    /// the shortest of any sagitta (a concave arc leaves the most at the toes, a convex one
    /// raises it), so its share at each station the largest. A span whose zones are not
    /// made (too short for them, or a station refused) is left out: the build refuses it.
    fn toe_laws(
        &self,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<Piece>, BeadError> {
        if plan.ends == [BeadEnd::Square; 2] {
            return Ok(Vec::new());
        }
        let across = self.meets_across_seam(&plan.within);
        let mut laws = Vec::new();
        for (j, &span) in plan.within.iter().enumerate() {
            if self.is_ring(span) {
                continue;
            }
            match self.span_segments(0.0, span, Self::shapes(plan, j, across), budget, cx) {
                Ok(pieces) => laws.extend(pieces.into_iter().filter(|p| p.ramp.is_some())),
                Err(BeadError::Refused(_) | BeadError::Unsupported(_)) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(laws)
    }

    /// Whether every span of `plan` is long enough for its shaped ends at the sagitta
    /// `sagitta` (the pin's `ends_fit`, #23931): a zone depends on the sagitta, so a fit
    /// is checked before it is named ([`Self::ends_at_fit`]).
    fn ends_fit(
        &self,
        sagitta: f64,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        if plan.ends == [BeadEnd::Square; 2] {
            return Ok(());
        }
        let across = self.meets_across_seam(&plan.within);
        for (j, &span) in plan.within.iter().enumerate() {
            if !self.is_ring(span) {
                self.span_segments(sagitta, span, Self::shapes(plan, j, across), budget, cx)?;
            }
        }
        Ok(())
    }

    /// `refused`, unless it names a sagitta's fit at which a span is too short for its
    /// shaped ends: then that refusal, so a fit is named only where its retry builds (the
    /// pin's `ends_at_sagitta_fit`).
    fn ends_at_fit(
        &self,
        refused: BeadError,
        sagitta: f64,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> BeadError {
        if plan.ends == [BeadEnd::Square; 2] {
            return refused;
        }
        let BeadError::Refused(BeadRefusal::BeadCutsFace { fit, .. }) = refused else {
            return refused;
        };
        match self.ends_fit(fit.mm().copysign(sagitta), plan, budget, cx) {
            Ok(()) => refused,
            Err(short) => short,
        }
    }

    /// The station at a tip `t`: the root, both toes on it, its parameters on each support
    /// (near `near`'s).
    fn tip_station(
        &self,
        t: f64,
        near: Option<&Station>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Station, BeadError> {
        let (root, tangent) = self
            .root_at(t)
            .ok_or(BeadError::Defect(BeadDefect::Station))?;
        let mut root_uv = [Point2::new(0.0, 0.0); 2];
        for (i, (s, uv)) in self.supports.iter().zip(&mut root_uv).enumerate() {
            let guess = near.and_then(|n| n.root_uv.get(i).copied());
            *uv = dropped(s.surface, root, guess, budget, cx)?
                .ok_or(BeadError::Defect(BeadDefect::Station))?;
        }
        Ok(Station {
            root,
            tangent,
            feet: [root; 2],
            uv: root_uv,
            root_uv,
        })
    }

    /// Refuses the arc of a shrunk section at `s` (its sagitta `h`) past the station's
    /// bound: the full section's check does not bound it, the toes' angles changing with
    /// the legs. Not read on a line between two planes, whose scaled section is the full
    /// one's shrunk about the root (the pin's `ramp_sagitta`).
    fn ramp_sagitta(&self, s: &Station, h: f64) -> Result<(), BeadError> {
        if h == 0.0 || self.straight() {
            return Ok(());
        }
        if h.abs() >= self.station_bound(s, h)? {
            return Err(BeadError::Refused(BeadRefusal::EndCutsFace { at: s.root }));
        }
        Ok(())
    }

    /// The stations the sagitta and the toes are checked at: at least [`CHECK_STATIONS`]
    /// over the joint and 4 between each two breaks; for spans (`within`, not the whole
    /// joint), only those inside them, and their ends, as the bead covers no more.
    fn check_stations(&self, within: &[[f64; 2]]) -> Vec<f64> {
        let spans = self.breaks.len().saturating_sub(1).max(1);
        let per = CHECK_STATIONS.div_ceil(spans).max(4);
        let mut ts = Vec::with_capacity(spans * per + 1);
        for pair in self.breaks.windows(2) {
            let &[lo, hi] = pair else { continue };
            ts.extend((0..per).map(|i| lo + (hi - lo) * i as f64 / per as f64));
        }
        ts.extend(self.breaks.last().copied());
        if within != [[self.lo, self.hi]] {
            ts.extend(within.iter().flatten().copied());
            ts.retain(|t| within.iter().any(|&[a, b]| (a..=b).contains(t)));
            ts.sort_by(f64::total_cmp);
            ts.dedup();
        }
        ts
    }

    /// At the check stations: each toe on its face (refused only where it is outside the
    /// face's trim at every period shift), and for an arc read here (`read`), the supports'
    /// proof of the arc ([`Self::arc_unproved`]) and the least bound on the sagitta
    /// ([`Self::station_bound`]). In a shaped end's zone ([`Self::toe_laws`]) the toes are
    /// read at the legs its law gives there, a station with a leg at or below the
    /// resolution's zone skipped (its toe is at the root), and the bound at the whole legs;
    /// a station not made there is skipped, the build refuses it (the pin's
    /// `toes_on_faces` and `sagitta_fit`); on a joint between faces it is refused here. On a
    /// joint between faces, then each toe's strip over the whole joint
    /// ([`Self::strips_on_faces`]).
    fn check(
        &self,
        sagitta: f64,
        plan: &Plan,
        read: bool,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let legs = self.legs();
        let laws = self.toe_laws(plan, budget, cx)?;
        let zone = cx.doc.resolution().zone().mm();
        let bound = read && sagitta != 0.0;
        let mut least = f64::INFINITY;
        let mut near: Option<Station> = None;
        for t in self.check_stations(&plan.within) {
            cx.stop.check()?;
            if let Some(ramp) = law_at(&laws, t) {
                let share = ramp.share(t);
                let scaled = legs.map(|z| z * share);
                if scaled.iter().all(|&z| z > zone) {
                    match self.try_station(t, scaled, near.as_ref(), None, budget, cx)? {
                        Ok(s) => {
                            self.toes_on_faces(&s, scaled, plan, budget, cx)?;
                            near = Some(s);
                        }
                        // a joint between faces: a station with no toe is refused here, not
                        // left to the build, its size searched at the weld's legs (the pin's
                        // `toes_held` on two bodies)
                        Err((i, miss)) if self.edge.is_none() => {
                            return Err(self.refusal(t, i, legs, miss, budget, cx)?);
                        }
                        Err(_) => {}
                    }
                }
                if bound
                    && let Ok(s) = self.try_station(t, legs, near.as_ref(), None, budget, cx)?
                {
                    least = least.min(self.arc_bound(&s, sagitta)?);
                    near = Some(s);
                }
                continue;
            }
            let s = self.station(t, legs, near.as_ref(), None, budget, cx)?;
            self.toes_on_faces(&s, legs, plan, budget, cx)?;
            if bound {
                least = least.min(self.arc_bound(&s, sagitta)?);
            }
            near = Some(s);
        }
        self.strips_on_faces(plan, budget, cx)?;
        if bound && sagitta > 0.0 {
            self.toe_normals_clear(legs, plan, budget, cx)?;
        }
        if bound && !self.straight() {
            return self.sagitta_within(sagitta, plan, least, budget, cx);
        }
        if bound && sagitta.abs() >= least {
            let fit = if least > 0.0 { least.next_down() } else { 0.0 };
            return Err(BeadError::Refused(BeadRefusal::BeadCutsFace {
                asked: Length::from_mm(sagitta.abs()),
                fit: Length::from_mm(fit),
            }));
        }
        Ok(())
    }

    /// Refuses a sagitta above the one that fits over the spans of `plan` (the pin's
    /// `sagitta_within` and `sagitta_bound` off a straight joint between planes): the float
    /// below the least of the lower ends [`Self::bound_over`] encloses over each span, the
    /// bound at the check stations, `upper`, the one it closes on. A span where no lower end
    /// above 0 is enclosed is refused as not certified, its feet's proof's own refusal first.
    fn sagitta_within(
        &self,
        sagitta: f64,
        plan: &Plan,
        upper: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let legs = self.legs();
        let mut fit = f64::INFINITY;
        for &span in &plan.within {
            match self.bound_over(legs, sagitta, span, upper, budget, cx)? {
                Ok((lower, _)) if lower > 0.0 => {
                    fit = fit.min(scx_num::interval::round_down(lower).max(0.0));
                }
                _ => {
                    let [a, b] = span;
                    let proof = self.prove_law(LegLaw::whole(legs), a, b, budget, cx)?;
                    return Err(BeadError::Unsupported(BeadUnsupported::NotCertified {
                        halvings: bound::BOUND_HALVINGS,
                        stations: proof.stations,
                    }));
                }
            }
        }
        if sagitta.abs() > fit {
            return Err(BeadError::Refused(BeadRefusal::BeadCutsFace {
                asked: Length::from_mm(sagitta.abs()),
                fit: Length::from_mm(fit),
            }));
        }
        Ok(())
    }

    /// Refuses a toe of `s` (at the legs `legs`) outside its face, naming the largest leg on
    /// that side whose toes hold over `plan` ([`Joint::room`]).
    fn toes_on_faces(
        &self,
        s: &Station,
        legs: [f64; 2],
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        for (i, sup) in self.supports.iter().enumerate() {
            let (Some(&uv), Some(&at), Some(&leg)) = (s.uv.get(i), s.feet.get(i), legs.get(i))
            else {
                continue;
            };
            if Self::toe_off_face(sup, uv) && !self.excused(at, legs) {
                return Err(self.toe_off(i, leg, at, plan, budget, cx)?);
            }
        }
        Ok(())
    }

    /// The refusal of a toe of support `i` at the leg `leg` off its face at `at`, naming the
    /// largest leg on that side whose toes hold over `plan` ([`Joint::room`]).
    fn toe_off(
        &self,
        i: usize,
        leg: f64,
        at: Point3,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<BeadError, BeadError> {
        let face = self
            .supports
            .get(i)
            .ok_or(BeadError::Defect(BeadDefect::Station))?
            .face;
        let room = Length::from_mm(self.room(i, plan, budget, cx)?);
        Ok(BeadError::Refused(BeadRefusal::ToeOffFace {
            face,
            leg: Length::from_mm(leg),
            at,
            room,
        }))
    }

    /// On a joint between faces, once the toes at the check stations hold: each support's
    /// strip from the root to the toe proved on its face over the whole joint at the full
    /// legs ([`Joint::strip_off_face`], the pin's `toes_on_bodies`), whatever the spans and
    /// shaped ends (stricter than needed, never looser, as the pin's). Nothing on a joint
    /// along an edge.
    fn strips_on_faces(
        &self,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        if self.edge.is_some() {
            return Ok(());
        }
        for (i, sup) in self.supports.iter().enumerate() {
            match self.strip_off_face(i, budget, cx)? {
                Strip::Held => {}
                Strip::Off(at) => return Err(self.toe_off(i, sup.leg, at, plan, budget, cx)?),
                Strip::Unproved(at) => return Err(self.strip_not_proved(i, at)),
            }
        }
        Ok(())
    }

    /// Refuses a convex arc where another face of the joint's part stands over the bead
    /// beyond a toe (the pin's `toe_normals_clear`): what the supports' own surfaces do not
    /// answer ([`Self::arc_unproved`]). Below the overhang bound the arc lies on the root's
    /// side of each toe's normal in the station's plane, and on the bead's side of each
    /// support's tangent there, so a face reaches it only across one of the toes' normals,
    /// between the toe and where the two normals meet (no farther than the chord, and the
    /// chord where they do not meet on the bead's side). At the check stations (sampled, as
    /// the toes on their faces are; a station not made is skipped, the build refuses it)
    /// each of those two segments is cast as a ray at the part ([`scx_bodyq::pick`]): the
    /// first face it meets past the toe, farther than the resolution's zone and not the
    /// support it starts on, must be the other support or lie beyond the segment. Nothing
    /// is read on a straight joint between two planes (the planar bead's) or a joint between
    /// two parts (as the pin's beads between two bodies).
    fn toe_normals_clear(
        &self,
        legs: [f64; 2],
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let [s1, s2] = &self.supports;
        let planar = matches!(self.curve, Curve::Line(_))
            && matches!(s1.surface, Surface::Plane(_))
            && matches!(s2.surface, Surface::Plane(_));
        if self.edge.is_none() || planar || !core::ptr::eq(s1.body, s2.body) {
            return Ok(());
        }
        let body = s1.body;
        let past = cx.doc.resolution().zone().mm();
        let station = || BeadError::Defect(BeadDefect::Station);
        let mut near: Option<Station> = None;
        for t in self.check_stations(&plan.within) {
            cx.stop.check()?;
            let Ok(s) = self.try_station(t, legs, near.as_ref(), None, budget, cx)? else {
                continue;
            };
            let [a, b] = s.feet;
            let chord = (b - a).length();
            let along = s.tangent.normalized().ok_or_else(station)?.as_vec();
            // each toe's normal in the station's plane, towards the side the other toe is on
            let mut normals = [along; 2];
            for (((m, sup), (&uv, &foot)), other) in normals
                .iter_mut()
                .zip(&self.supports)
                .zip(s.uv.iter().zip(&s.feet))
                .zip([b, a])
            {
                let n = normal_at(sup.surface, uv).ok_or_else(station)?;
                let mut unit = (n - along * n.dot(along))
                    .normalized()
                    .ok_or_else(station)?
                    .as_vec();
                if unit.dot(other - foot) < 0.0 {
                    unit = -unit;
                }
                *m = unit;
            }
            let [m1, m2] = normals;
            // where the two normals meet, a + s1 m1 = b + s2 m2: each segment's length
            let (across, turn) = (b - a, m1.cross(m2).dot(along));
            let reach = |product: Vec3| {
                let to_meet = product.dot(along) / turn;
                if to_meet.is_finite() && to_meet > 0.0 {
                    to_meet.min(chord)
                } else {
                    chord
                }
            };
            let segments = [
                (a, m1, reach(across.cross(m2)), s1.face, s2.face),
                (b, m2, reach(across.cross(m1)), s2.face, s1.face),
            ];
            near = Some(s);
            for (toe, normal, length, own, other) in segments {
                let hits = scx_bodyq::pick(
                    body,
                    toe,
                    normal,
                    EntityKind::Face,
                    Length::ZERO,
                    budget,
                    cx.stop,
                )
                .map_err(|e| match e {
                    BodyqError::Unsupported(cause) => {
                        BeadError::Unsupported(BeadUnsupported::FaceBeyondToeUnread { cause })
                    }
                    BodyqError::Exhausted { limit } => BeadError::Exhausted(Exhausted { limit }),
                    BodyqError::Cancelled => BeadError::Stopped,
                    // the ray is made from a station's toe and its unit normal
                    _ => station(),
                })?;
                let face_of = |h: &scx_bodyq::RayPicked| match h.entity {
                    Entity::Face(f) => Some(f),
                    _ => None,
                };
                let mut met = hits
                    .iter()
                    .filter(|h| h.depth > past && face_of(h).is_some_and(|f| f != own));
                let Some(first) = met.next() else {
                    continue;
                };
                // (an edge or a vertex is a hit of each face there, at one depth)
                let at_support = face_of(first) == Some(other)
                    || met
                        .take_while(|h| h.depth <= first.depth + past)
                        .any(|h| face_of(h) == Some(other));
                if first.depth > length || at_support {
                    continue;
                }
                let Some(face) = face_of(first) else {
                    continue;
                };
                return Err(BeadError::Unsupported(BeadUnsupported::FaceBeyondToe {
                    face,
                    at: first.at,
                }));
            }
        }
        Ok(())
    }

    /// The bound on the sagitta at `s`, an arc on supports that do not prove it refused.
    fn arc_bound(&self, s: &Station, sagitta: f64) -> Result<f64, BeadError> {
        let unproved = self.arc_unproved(s);
        if let Some(face) = unproved.and_then(|i| self.supports.get(i)).map(|s| s.face) {
            return Err(BeadError::Unsupported(BeadUnsupported::ArcOnSupport {
                face,
            }));
        }
        self.station_bound(s, sagitta)
    }

    /// Whether the toe `p` of a bead of `legs` lies in one of the joint's cut blocks: it
    /// counts as on its face, as the cut removes it (the pin's excused toes).
    fn excused(&self, p: Point3, legs: [f64; 2]) -> bool {
        let slack = crate::corner::slack(legs);
        self.cuts.iter().any(|c| c.holds(p, slack))
    }

    /// The joint's end at its start (`at_start`) or its end as a corner reads it at the
    /// sagitta `sagitta` (the pin's `CornerEnd` and `end_section`): its station's feet by
    /// a search, not a proof's pieces.
    fn end_reading(
        &self,
        at_start: bool,
        sagitta: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<EndReading, BeadError> {
        let t = if at_start { self.lo } else { self.hi };
        let (rows, s) = self.section_rows(t, self.legs(), sagitta, None, None, budget, cx)?;
        let mut root_normals = [Vec3::new(0.0, 0.0, 0.0); 2];
        for ((n, sup), &uv) in root_normals.iter_mut().zip(&self.supports).zip(&s.root_uv) {
            *n = normal_at(sup.surface, uv).ok_or(BeadError::Defect(BeadDefect::Station))?;
        }
        Ok(EndReading {
            root: s.root,
            away: if at_start { s.tangent } else { -s.tangent },
            feet: s.feet,
            root_normals,
            faces: self.supports.each_ref().map(|s| s.face),
            planar: self
                .supports
                .each_ref()
                .map(|s| matches!(s.surface, Surface::Plane(_))),
            length: run::length(self.curve, &self.breaks, self.lo, self.hi),
            rows,
        })
    }

    /// Whether the toe at `uv` lies outside `sup`'s face at every whole-period shift of a
    /// periodic surface's parameters.
    fn toe_off_face(sup: &Support<'_>, uv: Point2) -> bool {
        let Some(face) = sup.body.face(sup.face) else {
            return false;
        };
        let shifts = |d: &ParamDomain| match d {
            ParamDomain::Periodic { period, .. } => [-*period, 0.0, *period],
            _ => [0.0; 3],
        };
        let (su, sv) = (shifts(&sup.domain.u), shifts(&sup.domain.v));
        !su.iter().any(|&du| {
            sv.iter().any(|&dv| {
                face.contains_uv(Point2::new(uv.x + du, uv.y + dv)) != Some(UvSide::Outside)
            })
        })
    }

    /// The open bound on `|sagitta|` at the station `s`: with `c` the chord and `β_i` the
    /// angle at toe `i` between the chord and the face's direction back toward the joint in
    /// the station's plane, concave `(c / 2) tan(min β / 2)`; convex the overhang bound
    /// `(c / 2) tan((π / 2 - max β) / 2)`, 0 where a toe is square or obtuse.
    fn station_bound(&self, s: &Station, sagitta: f64) -> Result<f64, BeadError> {
        let [a, b] = s.feet;
        let mut toes = [0.0_f64; 2];
        for (i, (toe, other)) in toes.iter_mut().zip([b, a]).enumerate() {
            let (Some(sup), Some(&uv), Some(&foot)) =
                (self.supports.get(i), s.uv.get(i), s.feet.get(i))
            else {
                return Err(BeadError::Defect(BeadDefect::Station));
            };
            let n = normal_at(sup.surface, uv).ok_or(BeadError::Defect(BeadDefect::Station))?;
            let mut d = n.cross(s.tangent);
            if d.dot(s.root - foot) < 0.0 {
                d *= -1.0;
            }
            let c = other - foot;
            *toe = fmath::atan2(c.cross(d).length(), c.dot(d));
        }
        let half = 0.5 * b.distance(a);
        let [b1, b2] = toes;
        Ok(if sagitta < 0.0 {
            half * fmath::tan(0.5 * b1.min(b2))
        } else {
            let lean = (core::f64::consts::FRAC_PI_2 - b1.max(b2)).max(0.0);
            half * fmath::tan(0.5 * lean)
        })
    }

    /// The first support on which an arc at `s` is not proved clear of the surface by the
    /// bound at its toe: a plane the other toe does not rise off on the bead's side, or a
    /// surface other than the outside of a cylinder, a cone or a sphere (in the station's
    /// plane their section bounds a convex region, on one side of each of its tangents).
    fn arc_unproved(&self, s: &Station) -> Option<usize> {
        for (i, sup) in self.supports.iter().enumerate() {
            let (Some(&uv), Some(&root_uv), Some(&foot), Some(&other)) = (
                s.uv.get(i),
                s.root_uv.get(i),
                s.feet.get(i),
                s.feet.get(1 - i),
            ) else {
                return Some(i);
            };
            match sup.surface {
                Surface::Plane(_) => {
                    let (Some(across), Some(&across_uv)) =
                        (self.supports.get(1 - i), s.root_uv.get(1 - i))
                    else {
                        return Some(i);
                    };
                    let (Some(n), Some(m)) = (
                        normal_at(sup.surface, uv),
                        normal_at(across.surface, across_uv),
                    ) else {
                        return Some(i);
                    };
                    // the other face's direction from the root, and the other toe, off the
                    // plane on one side (a NaN is not)
                    let rise = n.dot(m.cross(s.tangent) * across.side);
                    let lift = rise * n.dot(other - foot);
                    if lift.is_nan() || lift <= 0.0 {
                        return Some(i);
                    }
                    continue;
                }
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => {}
                _ => return Some(i),
            }
            let Some(at_root) = normal_at(sup.surface, root_uv) else {
                return Some(i);
            };
            let towards = if at_root.dot(other - s.root) < 0.0 {
                -1.0
            } else {
                1.0
            };
            let j = sup.surface.jet::<2>(uv, [Approach::Above; 2]);
            let (Some(du), Some(dv), Some(duu), Some(dvv)) =
                (j.get(1, 0), j.get(0, 1), j.get(2, 0), j.get(0, 2))
            else {
                return Some(i);
            };
            let Some(n) = du.cross(dv).normalized() else {
                return Some(i);
            };
            let n = n.as_vec() * towards;
            // the normal curvatures along u and along v, towards the bead where positive
            let (ku, kv) = (duu.dot(n) / du.dot(du), dvv.dot(n) / dv.dot(dv));
            let rounding = 1e-9 * ku.abs().max(kv.abs());
            let outside = ku <= rounding && kv <= rounding;
            if !(outside && (other - foot).dot(n) > 0.0) {
                return Some(i);
            }
        }
        None
    }

    /// The station's section rows at the legs `legs`: the chord's toes, or the arc's rows.
    #[allow(clippy::too_many_arguments)]
    fn section_rows(
        &self,
        t: f64,
        legs: [f64; 2],
        sagitta: f64,
        near: Option<&Station>,
        proof: Option<&SegmentProof>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Row, Station), BeadError> {
        let s = self.station(t, legs, near, proof, budget, cx)?;
        let [a, b] = s.feet;
        if sagitta == 0.0 {
            return Ok((vec![[a.x, a.y, a.z, 1.0], [b.x, b.y, b.z, 1.0]], s));
        }
        let convex = (a + (b - a) * 0.5) - s.root;
        let arc = BeadArc::new(a, b, s.tangent, convex, sagitta)
            .ok_or(BeadError::Defect(BeadDefect::Net))?;
        Ok((arc.rows(), s))
    }

    /// `a..b` split at the joint's breaks inside it, ends included.
    fn segment_breaks(&self, a: f64, b: f64) -> Vec<f64> {
        let gap = 1e-9 * (b - a);
        let mut breaks = vec![a];
        breaks.extend(
            self.breaks
                .iter()
                .copied()
                .filter(|&x| x > a + gap && x < b - gap),
        );
        breaks.push(b);
        breaks
    }

    /// The crown's net over `[a, b]` and its two sides, the toes' curves: stations doubled
    /// until the net holds to [`FIT`] at the midpoints, each solved from the segment's
    /// proved feet `proof` (none: searched). With `ramp`, `a..b` is a shaped end's zone: the
    /// net's parameter is [`Ramp::params`]'s, each station's legs and sagitta the whole
    /// ones times its share there, the tip's section the root alone, and each arc read
    /// against its station's bound ([`Self::ramp_sagitta`]).
    #[allow(clippy::too_many_arguments)]
    fn segment(
        &self,
        a: f64,
        b: f64,
        sagitta: f64,
        proof: Option<&SegmentProof>,
        ramp: Option<Ramp>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(NurbsSurface<3>, [NurbsCurve<3>; 2]), BeadError> {
        let breaks = self.segment_breaks(a, b);
        let spans = breaks.len().saturating_sub(1).max(1);
        let legs = self.legs();
        let share = |t: f64| ramp.map_or(1.0, |r| r.share(t));
        let station_of = |u: f64| ramp.map_or(u, |r| r.station_of(u));
        let across = if sagitta == 0.0 { 2 } else { 5 };
        // at least four stations, the cubic's least
        let mut count = 3_usize.div_ceil(spans).max(1);
        let mut worst = f64::INFINITY;
        let mut made = 0;
        for _ in 0..REFINEMENTS {
            cx.stop.check()?;
            let us = match ramp {
                Some(r) => r.params((count * spans).max(4)),
                None => spread(&breaks, count),
            };
            made = us.len();
            let mut rows = Vec::with_capacity(us.len());
            let mut tips = Vec::with_capacity(us.len());
            let mut solved: Vec<Station> = Vec::with_capacity(us.len());
            for &u in &us {
                let t = station_of(u);
                let f = share(t);
                if f == 0.0 {
                    let s = self.tip_station(t, solved.last(), budget, cx)?;
                    rows.push(vec![[s.root.x, s.root.y, s.root.z, 1.0]; across]);
                    tips.push(true);
                    solved.push(s);
                    continue;
                }
                let (z, h) = (legs.map(|z| z * f), sagitta * f);
                let (row, s) = self.section_rows(t, z, h, solved.last(), proof, budget, cx)?;
                if ramp.is_some() {
                    self.ramp_sagitta(&s, h)?;
                }
                rows.push(row);
                tips.push(false);
                solved.push(s);
            }
            if ramp.is_some() {
                weigh_tips(&mut rows, &tips)?;
            }
            let (net, feet) = net_through_rows(&us, &rows, sagitta)?;
            let crown = Surface::Nurbs(Arc::new(net));
            worst = 0.0;
            for (j, pair) in us.windows(2).enumerate() {
                let &[lo, hi] = pair else { continue };
                let u = 0.5 * (lo + hi);
                let t = station_of(u);
                let f = share(t);
                if f == 0.0 {
                    continue;
                }
                let (z, h) = (legs.map(|z| z * f), sagitta * f);
                let (row, s) = self.section_rows(t, z, h, solved.get(j), proof, budget, cx)?;
                if ramp.is_some() {
                    self.ramp_sagitta(&s, h)?;
                }
                let point = |h: &[f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
                let (Some(first), Some(last)) = (row.first(), row.last()) else {
                    continue;
                };
                let middle = if sagitta == 0.0 {
                    point(first).midpoint(point(last))
                } else {
                    row.get(2).map_or_else(|| point(first), point)
                };
                for (v, want) in [(0.0, point(first)), (0.5, middle), (1.0, point(last))] {
                    let got = crown.point(Point2::new(u, v));
                    worst = worst.max(got.distance(want));
                }
            }
            if worst <= FIT {
                let Surface::Nurbs(net) = crown else {
                    return Err(BeadError::Defect(BeadDefect::Net));
                };
                let net = Arc::try_unwrap(net).unwrap_or_else(|a| (*a).clone());
                return Ok((net, feet));
            }
            count *= 2;
        }
        Err(BeadError::Unsupported(BeadUnsupported::NetPastCap {
            asked: FIT,
            reached: worst,
            stations: made,
        }))
    }

    /// Support `i`'s rung at the station `full` (at `t`): a line on a plane, else the cubic
    /// through toes at shares of the leg, doubled until it holds to [`FIT`] against the
    /// surface at samples; and whether it was fitted (off the surface between its toes).
    fn rung(
        &self,
        i: usize,
        t: f64,
        full: &Station,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Curve, Extent1d, bool), BeadError> {
        let net = BeadError::Defect(BeadDefect::Net);
        let (Some(sup), Some(&foot)) = (self.supports.get(i), full.feet.get(i)) else {
            return Err(net);
        };
        if matches!(sup.surface, Surface::Plane(_)) {
            let line = Line::through(full.root, foot).map_err(|_| net.clone())?;
            let ivl = Extent1d::new(0.0, 1.0).ok_or_else(|| net.clone())?;
            return Ok((Curve::Line(line), ivl, false));
        }
        let mut count = RUNG_POINTS;
        loop {
            cx.stop.check()?;
            let mut points = vec![full.root];
            for k in 1..=count {
                let share = k as f64 / count as f64;
                let legs = self.legs().map(|z| z * share);
                let s = self.station(t, legs, Some(full), None, budget, cx)?;
                points.push(s.feet.get(i).copied().ok_or_else(|| net.clone())?);
            }
            let mut params = Vec::with_capacity(points.len());
            let mut run = 0.0;
            params.push(run);
            for pair in points.windows(2) {
                let &[p, q] = pair else { continue };
                run += p.distance(q);
                params.push(run);
            }
            let data: Vec<[f64; 3]> = points.iter().map(|p| p.to_array()).collect();
            let curve = interpolate(&data, &params, 3, &End::Point, &End::Point)
                .map_err(|_| net.clone())?
                .into_curve()
                .map_err(|_| net.clone())?;
            let ivl = curve.domain();
            let curve = Curve::Nurbs(Arc::new(curve));
            let samples = 2 * count;
            let mut worst = 0.0_f64;
            let mut near = None;
            for k in 1..samples {
                let p =
                    curve.point(ivl.min() + (ivl.max() - ivl.min()) * k as f64 / samples as f64);
                let uv = dropped(sup.surface, p, near, budget, cx)?.ok_or_else(|| net.clone())?;
                worst = worst.max(p.distance(sup.surface.point(uv)));
                near = Some(uv);
            }
            if worst <= FIT {
                return Ok((curve, ivl, true));
            }
            if count >= RUNG_POINTS_CAP {
                return Err(BeadError::Unsupported(BeadUnsupported::NetPastCap {
                    asked: FIT,
                    reached: worst,
                    stations: count,
                }));
            }
            count *= 2;
        }
    }

    /// The body: each span of `plan` cut into its segments (four for a ring; else a shaped
    /// end's zone at each end that has one and the rest between), each a crown net and two
    /// side faces, capped at each square end of an open span (none where two spans meet
    /// across a closed joint's seam). A zone ends in a tip, the root alone: its crown
    /// closes there on a collapsed edge, its side faces have no rung.
    #[allow(clippy::too_many_lines)]
    fn build(
        &self,
        sagitta: f64,
        plan: &Plan,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Bead, BeadError> {
        let net_defect = || BeadError::Defect(BeadDefect::Net);
        let legs = self.legs();
        let across = self.meets_across_seam(&plan.within);
        let last = plan.within.len().saturating_sub(1);
        // the cuts (the joint's parameter, and whether a tip), the segments between and the
        // caps (a cut, and whether the span's end)
        let mut cuts: Vec<(f64, bool)> = Vec::new();
        let mut segs: Vec<Seg> = Vec::new();
        let mut caps: Vec<(usize, bool)> = Vec::new();
        for (j, &span) in plan.within.iter().enumerate() {
            let ring = self.is_ring(span);
            let shapes = Self::shapes(plan, j, across);
            let pieces = if ring {
                let [lo, hi] = span;
                let at = |i: usize| lo + (hi - lo) * i as f64 / CLOSED_SEGMENTS as f64;
                (0..CLOSED_SEGMENTS)
                    .map(|i| Piece {
                        a: at(i),
                        b: at(i + 1),
                        ramp: None,
                    })
                    .collect()
            } else {
                self.span_segments(sagitta, span, shapes, budget, cx)?
            };
            let first = cuts.len();
            let start = pieces.first().ok_or_else(net_defect)?;
            cuts.push((start.a, start.tip(false)));
            for (k, p) in pieces.iter().enumerate() {
                let near = cuts.len() - 1;
                let far = if k + 1 < pieces.len() {
                    cuts.push((p.b, p.tip(true)));
                    cuts.len() - 1
                } else if ring {
                    first
                } else if across && j == last {
                    0
                } else {
                    cuts.push((p.b, p.tip(true)));
                    cuts.len() - 1
                };
                segs.push(Seg {
                    piece: *p,
                    near,
                    far,
                    proof: None,
                });
            }
            if !ring {
                let end = segs.last().map_or(first, |s| s.far);
                let capped = [!(across && j == 0), !(across && j == last)];
                for ((cut, at_end), (&c, &shape)) in [(first, false), (end, true)]
                    .into_iter()
                    .zip(capped.iter().zip(&shapes))
                {
                    if c && shape == BeadEnd::Square {
                        caps.push((cut, at_end));
                    }
                }
            }
        }
        let ramped = if segs.iter().any(|s| s.piece.ramp.is_some()) {
            Some(built(Owed::FootRamp)?)
        } else {
            None
        };
        let built = built(self.owed)?;
        // the feet proved over each segment first, a shaped end's zone under its leg law
        // (the pin's `prove_law`): every station of it is solved from them, but a zone's
        // nearer its tip than the proof reaches, which are searched
        let mut proofs = Vec::with_capacity(segs.len());
        for seg in &mut segs {
            cx.stop.check()?;
            let law = LegLaw {
                legs: self.legs(),
                ramp: seg.piece.ramp,
            };
            seg.proof = Some(proofs.len());
            proofs.push(self.prove_law(law, seg.piece.a, seg.piece.b, budget, cx)?);
        }
        let proof_of = |seg: &Seg| seg.proof.and_then(|i| proofs.get(i));
        let mut points: Vec<Point3> = Vec::with_capacity(3 * cuts.len());
        let mut collapsed: Vec<usize> = Vec::new();
        let mut edges: Vec<SplineEdge> = Vec::new();
        // per cut: its station, its first point, and its rung and section edges' indices
        // (none at a tip, which has its collapsed edge's index among the collapsed)
        let mut stations: Vec<Station> = Vec::with_capacity(cuts.len());
        let mut bases: Vec<usize> = Vec::with_capacity(cuts.len());
        let mut cut_edges: Vec<Result<[usize; 3], usize>> = Vec::with_capacity(cuts.len());
        let mut near: Option<Station> = None;
        for (c, &(t, tip)) in cuts.iter().enumerate() {
            cx.stop.check()?;
            let base = points.len();
            bases.push(base);
            if tip {
                let s = self.tip_station(t, near.as_ref(), budget, cx)?;
                points.push(s.root);
                cut_edges.push(Err(collapsed.len()));
                collapsed.push(base);
                stations.push(s);
                near = Some(s);
                continue;
            }
            // the cut's feet from the proved segment that starts there, else the one that
            // ends there
            let proof = segs
                .iter()
                .find(|s| s.near == c && s.proof.is_some())
                .or_else(|| segs.iter().find(|s| s.far == c && s.proof.is_some()))
                .and_then(proof_of);
            let s = self.station(t, legs, near.as_ref(), proof, budget, cx)?;
            points.extend([s.root, s.feet[0], s.feet[1]]);
            let mut rungs = [0_usize; 2];
            for (i, r) in rungs.iter_mut().enumerate() {
                let (curve, interval, fitted) = self.rung(i, t, &s, budget, cx)?;
                *r = edges.len();
                edges.push(SplineEdge {
                    curve,
                    interval,
                    ends: [base, base + 1 + i],
                    accuracy: fitted.then(|| Arc::clone(&built)),
                });
            }
            let (curve, interval) = section_edge(&s, sagitta).ok_or_else(net_defect)?;
            let section = edges.len();
            edges.push(SplineEdge {
                curve,
                interval,
                ends: [base + 1, base + 2],
                accuracy: None,
            });
            cut_edges.push(Ok([rungs[0], rungs[1], section]));
            stations.push(s);
            near = Some(s);
        }
        // a cut's point `k` (0 the root, then each toe's): a tip's one point for all
        let p = |cut: usize, k: usize| -> Result<usize, BeadError> {
            let base = bases.get(cut).copied().ok_or_else(net_defect)?;
            Ok(match cut_edges.get(cut) {
                Some(Err(_)) => base,
                _ => base + k,
            })
        };
        // each segment's net, its root's edge and its toes' edges
        let mut made: Vec<(NurbsSurface<3>, usize, [usize; 2], [Extent1d; 2])> =
            Vec::with_capacity(segs.len());
        for seg in &segs {
            let Piece { a, b, ramp } = seg.piece;
            let (net, [foot1, foot2]) =
                self.segment(a, b, sagitta, proof_of(seg), ramp, budget, cx)?;
            let root = edges.len();
            edges.push(SplineEdge {
                curve: self.curve.clone(),
                interval: Extent1d::new(a, b).ok_or_else(net_defect)?,
                ends: [p(seg.near, 0)?, p(seg.far, 0)?],
                accuracy: None,
            });
            let accuracy = ramped.as_ref().filter(|_| ramp.is_some()).unwrap_or(&built);
            let mut foot_edges = [0_usize; 2];
            let domains = [foot1.domain(), foot2.domain()];
            for (k, (foot, e)) in [foot1, foot2].into_iter().zip(&mut foot_edges).enumerate() {
                *e = edges.len();
                edges.push(SplineEdge {
                    interval: foot.domain(),
                    curve: Curve::Nurbs(Arc::new(foot)),
                    ends: [p(seg.near, 1 + k)?, p(seg.far, 1 + k)?],
                    accuracy: Some(Arc::clone(accuracy)),
                });
            }
            made.push((net, root, foot_edges, domains));
        }
        let collapsed_edge = |k: usize| edges.len() + k;
        let mut faces: Vec<SplineFace> = Vec::new();
        let mut crowns_at = Vec::with_capacity(segs.len());
        let mut sides_at: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        for (seg, (net, root, foot_edges, domains)) in segs.iter().zip(made) {
            let (Some(near_edges), Some(far_edges)) =
                (cut_edges.get(seg.near), cut_edges.get(seg.far))
            else {
                return Err(net_defect());
            };
            let Piece { a, b, ramp } = seg.piece;
            // the crown's loop runs counter-clockwise in (u, v): toe 1's curve at v = 0, the
            // far section (or tip), toe 2's curve back at v = 1, the near section (or tip)
            // back
            let mid = 0.5 * (a + b);
            let crown = Surface::Nurbs(Arc::new(net));
            let (cp, cu, cv) = partials(&crown, Point2::new(mid, 0.5)).ok_or_else(net_defect)?;
            let root_mid = self.curve.point(ramp.map_or(mid, |r| r.station_of(mid)));
            let front = if cu.cross(cv).dot(cp - root_mid) > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let end_of = |e: &Result<[usize; 3], usize>| match *e {
                Ok([_, _, section]) => section,
                Err(k) => collapsed_edge(k),
            };
            let (far_end, near_end) = (end_of(far_edges), end_of(near_edges));
            // in a zone the net closes to the tip: each use there is stated, an iso line
            let mut pcurves = Vec::new();
            if ramp.is_some() {
                let line = |o: (f64, f64), d: (f64, f64)| {
                    Line2::new(Point2::new(o.0, o.1), Vec2::new(d.0, d.1))
                        .map(Curve2::Line)
                        .map_err(|_| net_defect())
                };
                let [d1, d2] = domains;
                pcurves.push(SplinePcurve {
                    edge: foot_edges[0],
                    sense: Sense::Forward,
                    pcurve: line((0.0, 0.0), (1.0, 0.0))?,
                    interval: d1,
                });
                pcurves.push(SplinePcurve {
                    edge: foot_edges[1],
                    sense: Sense::Reversed,
                    pcurve: line((0.0, 1.0), (1.0, 0.0))?,
                    interval: d2,
                });
                let unit = Extent1d::new(0.0, 1.0).ok_or_else(net_defect)?;
                for (e, u, sense) in [
                    (far_edges, b, Sense::Forward),
                    (near_edges, a, Sense::Reversed),
                ] {
                    if let Err(k) = *e {
                        pcurves.push(SplinePcurve {
                            edge: collapsed_edge(k),
                            sense,
                            pcurve: line((u, 0.0), (0.0, 1.0))?,
                            interval: unit,
                        });
                    }
                }
            }
            crowns_at.push(faces.len());
            faces.push(SplineFace {
                pcurves,
                surface: crown,
                front,
                loops: vec![vec![
                    (foot_edges[0], Sense::Forward),
                    (far_end, Sense::Forward),
                    (foot_edges[1], Sense::Reversed),
                    (near_end, Sense::Reversed),
                ]],
            });
            // each side face on its support: joint, far rung, toe's curve back, near rung
            // back runs counter-clockwise about `e × b = side · n` (no rung at a tip)
            for (i, sup) in self.supports.iter().enumerate() {
                let rung = |e: &Result<[usize; 3], usize>| match *e {
                    Ok(r) => r.get(i).copied(),
                    Err(_) => None,
                };
                let foot = foot_edges.get(i).copied().ok_or_else(net_defect)?;
                let mut ring = vec![(root, Sense::Forward)];
                ring.extend(rung(far_edges).map(|r| (r, Sense::Forward)));
                ring.push((foot, Sense::Reversed));
                ring.extend(rung(near_edges).map(|r| (r, Sense::Reversed)));
                let lp: Vec<(usize, Sense)> = if sup.side > 0.0 {
                    ring
                } else {
                    ring.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
                };
                if let Some(at) = sides_at.get_mut(i) {
                    at.push(faces.len());
                }
                faces.push(SplineFace {
                    pcurves: Vec::new(),
                    surface: sup.surface.clone(),
                    // the bead lies on the face's air side: outward from it is into the part
                    front: if sup.solid_front {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    loops: vec![lp],
                });
            }
        }
        let mut ends_at = Vec::with_capacity(caps.len());
        for (cut, at_end) in caps {
            let (Some(s), Some(&Ok([r1, r2, sec]))) = (stations.get(cut), cut_edges.get(cut))
            else {
                return Err(net_defect());
            };
            let [f1, f2] = s.feet;
            let frame = Frame::new(s.root, s.tangent, f1 - s.root).ok_or_else(net_defect)?;
            let lp = if (f1 - s.root).cross(f2 - s.root).dot(s.tangent) > 0.0 {
                vec![
                    (r1, Sense::Forward),
                    (sec, Sense::Forward),
                    (r2, Sense::Reversed),
                ]
            } else {
                vec![
                    (r2, Sense::Forward),
                    (sec, Sense::Reversed),
                    (r1, Sense::Reversed),
                ]
            };
            ends_at.push(faces.len());
            faces.push(SplineFace {
                pcurves: Vec::new(),
                surface: Surface::Plane(Plane::new(frame)),
                // the bead runs along the tangent from a start cap, to an end cap
                front: if at_end {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
                loops: vec![lp],
            });
        }
        let layout = SplineBody {
            collapsed,
            points,
            edges,
            faces,
            kind: BodyKind::Solid,
        };
        cx.stop.check()?;
        let made = spline_body(&layout, cx).map_err(|e| BeadError::Defect(BeadDefect::Build(e)))?;
        let ids = &made.faces.faces;
        let id = |k: usize| ids.get(k).copied().ok_or_else(net_defect);
        let ids_of = |at: &[usize]| at.iter().map(|&k| id(k)).collect::<Result<Vec<_>, _>>();
        let faces = BeadFaces {
            crowns: ids_of(&crowns_at)?,
            sides: [ids_of(&sides_at[0])?, ids_of(&sides_at[1])?],
            ends: ids_of(&ends_at)?,
        };
        Ok(Bead {
            done: Done::new(made.body, Changes::default(), Report::empty(budget.used())),
            faces,
            section: None,
        })
    }
}

/// The ramp of the shaped end's zone `laws` holds `t` in, if any.
fn law_at(laws: &[Piece], t: f64) -> Option<Ramp> {
    laws.iter()
        .find(|p| p.a.min(p.b) <= t && t <= p.a.max(p.b))
        .and_then(|p| p.ramp)
}

/// The most of `a cos θ + b sin θ` over `θ` in `[0, turn]`: at an end, or at the peak
/// `atan2(b, a)` where that lies inside.
fn arc_max(a: f64, b: f64, turn: f64) -> f64 {
    let (s, c) = fmath::sin_cos(turn);
    let ends = a.max(a * c + b * s);
    let mut peak = fmath::atan2(b, a);
    if peak < 0.0 {
        peak += core::f64::consts::TAU;
    }
    if peak <= turn {
        ends.max(fmath::hypot(a, b))
    } else {
        ends
    }
}

/// Gives each tip's row (`tips`; the root repeated, weights 1) the weights of the row next
/// to it, the next first, so the net's weights stay the arc's along the zone.
fn weigh_tips(rows: &mut [Row], tips: &[bool]) -> Result<(), BeadError> {
    for i in 0..rows.len() {
        if tips.get(i) != Some(&true) {
            continue;
        }
        let from = [i.checked_add(1), i.checked_sub(1)]
            .into_iter()
            .flatten()
            .find(|&j| tips.get(j) == Some(&false))
            .ok_or(BeadError::Defect(BeadDefect::Net))?;
        let weights: Vec<f64> = rows
            .get(from)
            .ok_or(BeadError::Defect(BeadDefect::Net))?
            .iter()
            .map(|h| h[3])
            .collect();
        let row = rows.get_mut(i).ok_or(BeadError::Defect(BeadDefect::Net))?;
        for (h, w) in row.iter_mut().zip(weights) {
            *h = [h[0] * w, h[1] * w, h[2] * w, w];
        }
    }
    Ok(())
}

/// The stations over `breaks`: each stretch split evenly into `count`, and the last break.
fn spread(breaks: &[f64], count: usize) -> Vec<f64> {
    let mut ts = Vec::with_capacity(breaks.len() * count + 1);
    for pair in breaks.windows(2) {
        let &[lo, hi] = pair else { continue };
        ts.extend((0..count).map(|i| lo + (hi - lo) * i as f64 / count as f64));
    }
    ts.extend(breaks.last().copied());
    ts
}

/// The station's section edge from toe 1 to toe 2: the chord, or the arc as an exact
/// circle.
fn section_edge(s: &Station, sagitta: f64) -> Option<(Curve, Extent1d)> {
    let [a, b] = s.feet;
    if sagitta == 0.0 {
        return Some((
            Curve::Line(Line::through(a, b).ok()?),
            Extent1d::new(0.0, 1.0)?,
        ));
    }
    let arc = BeadArc::new(a, b, s.tangent, (a + (b - a) * 0.5) - s.root, sagitta)?;
    Some((arc.curve()?, Extent1d::new(0.0, arc.turn)?))
}

/// The rational net through the rows at the stations `ts`: each column's homogeneous points
/// interpolated cubic along `u`, across degree 1 (the chord) or 2 in two pieces (the arc);
/// and its sides, the toes' curves (their weights 1).
fn net_through_rows(
    ts: &[f64],
    rows: &[Row],
    sagitta: f64,
) -> Result<(NurbsSurface<3>, [NurbsCurve<3>; 2]), BeadError> {
    let net = || BeadError::Defect(BeadDefect::Net);
    let across = if sagitta == 0.0 { 2 } else { 5 };
    let mut columns = Vec::with_capacity(across);
    for j in 0..across {
        let data: Vec<[f64; 4]> = rows
            .iter()
            .map(|r| r.get(j).copied().ok_or_else(net))
            .collect::<Result<_, _>>()?;
        columns.push(interpolate(&data, ts, 3, &End::Point, &End::Point).map_err(|_| net())?);
    }
    let first = columns.first().ok_or_else(net)?;
    let u = first.knot_vector().clone();
    let count = first.points().len();
    let mut weighted = Vec::with_capacity(count * across);
    let mut weights = Vec::with_capacity(count * across);
    for i in 0..count {
        for c in &columns {
            let &[x, y, z, w] = c.points().get(i).ok_or_else(net)?;
            if w.is_nan() || w <= 0.0 {
                return Err(net());
            }
            weighted.push([x, y, z]);
            weights.push(w);
        }
    }
    let v = if sagitta == 0.0 {
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
    } else {
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0])
    }
    .map_err(|_| net())?;
    let surface = NurbsSurface::from_homogeneous(
        u.clone(),
        v,
        Net::new(count, across, weighted).map_err(|_| net())?,
        Net::new(count, across, weights).map_err(|_| net())?,
    )
    .map_err(|_| net())?;
    // the toes' columns, their weights 1: the cubic through the toes themselves
    let side = |c: &scx_nurbs::fit::Spline<4>| {
        let points: Vec<[f64; 3]> = c.points().iter().map(|&[x, y, z, _]| [x, y, z]).collect();
        NurbsCurve::new(u.clone(), points, None).map_err(|_| net())
    };
    let sides = [
        side(columns.first().ok_or_else(net)?)?,
        side(columns.last().ok_or_else(net)?)?,
    ];
    Ok((surface, sides))
}

/// The accuracy recorded on a fitted edge, a toe's curve or a rung off a plane: the fit it
/// was built to, checked at samples, owed `owed`'s proof ([`Owed::FootNet`] along an edge,
/// [`Owed::FacesJoint`] between faces).
fn built(owed: Owed) -> Result<Arc<Recorded>, BeadError> {
    let acc = Accuracy::new(Length::from_mm(FIT)).ok_or(BeadError::Defect(BeadDefect::Net))?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Sampled { owed },
    }))
}

/// The legs checked (finite, above the resolution's `zone`) and the crown as a signed
/// sagitta, positive convex.
fn legs_and_sagitta(legs: [Length; 2], crown: Crown, zone: Length) -> Result<f64, BeadError> {
    let refused = |r| BeadError::Refused(r);
    for d in legs {
        if !d.mm().is_finite() {
            return Err(refused(BeadRefusal::Size { value: d.mm() }));
        }
        if d.mm() <= zone.mm() {
            return Err(refused(BeadRefusal::BelowResolution {
                length: d,
                floor: zone,
            }));
        }
    }
    Ok(match crown {
        Crown::Flat => 0.0,
        Crown::Convex(h) | Crown::Concave(h) => {
            if !(h.mm().is_finite() && h.mm() > zone.mm()) {
                return Err(refused(BeadRefusal::Crown { sagitta: h }));
            }
            if matches!(crown, Crown::Convex(_)) {
                h.mm()
            } else {
                -h.mm()
            }
        }
    })
}

/// The interval's ends and `curve`'s knots strictly between them.
fn breaks(curve: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    let gap = 1e-9 * (hi - lo);
    let mut out = vec![lo];
    if let Curve::Nurbs(n) = curve {
        let mut last = lo;
        for &k in n.knots() {
            if k > lo + gap && k < hi - gap && k > last {
                out.push(k);
                last = k;
            }
        }
    }
    out.push(hi);
    out
}
