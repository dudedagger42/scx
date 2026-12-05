// Written for solidcorex. Apache-2.0.
//! Corners (row `BL9`; research 80 §5.6, R11-R17): [`classify`] routes every planned corner
//! to the builder that takes it, [`setbacks`] gives the setback distances along each round
//! at a corner in closed form, and the corner solves (crate-private) trim the rounds at a
//! mitre or a ball and give the ribs and faces they meet on.
//!
//! **Routes.** [`classify`] is total: an exhaustive match on the plan's [`CornerKind`], with
//! no arm that refuses. A corner is [`CornerRoute::Built`] where this row builds it: an end
//! cut by one end face at a vertex of three edges, a plain join, a turn of two equal plane
//! rounds meeting on one sharp edge (a mitre: the two cylinders meet on their bisector plane,
//! in one ellipse), and three equal plane rounds of one convexity meeting at a vertex of
//! three edges (a ball: the sphere of the same radius about the point the three axes meet,
//! the zero-setback case; or, where two equal rounds `r` meet a larger round `R >= 2 r`
//! square to both, a suitcase corner: the torus the small ball sweeps about the large round's
//! axis, row `BL13`; or four or more equal plane rounds of one convexity at a vertex of no
//! other edge whose supports one ball touches, row `BL29b`, the shrunk solid's corner a
//! point, where without one ball the corner splits and is [`CornerRoute::Unsupported`] with
//! `BL29c`; or three equal rounds beside faces of which one or more is a cylinder, a cone or
//! a sphere, on the ball that touches all three, row `PF898`), and a corner where rounds of both convexities meet, built in two
//! passes, the concave rounds first and the convex ones on that body (row `BL11`: each
//! pass's corners are of one convexity, and the convex round ends on the fillet's tangent
//! line, an end or a smooth end the passes build in closed form). A corner the vertex blend
//! fills (row `BL14d`) is [`CornerRoute::ViaSetback`], with why it cannot take a closed form
//! ([`SetbackWhy`]). A corner another row builds without a setback is
//! [`CornerRoute::Unsupported`] with that row (`BL10`: ends that run out, and smooth ends
//! other than the plane round along a line, whose plane cap is built here; `BL12`: a cliff
//! other than two concave rounds run on onto plane cliffs meeting on a
//! line in their shared support, which is built here;
//! `BL22b`: a chord's or a chamfer's corner off the closed forms `BL15` and `BL22` build,
//! the mitre of two, the facet and the apex of three or more). A corner where a
//! round sized by a law or a chord width ([`SetbackWhy::SizeNotRadius`]) or a Smooth or Conic
//! round ([`SetbackWhy::Section`]) meets is the vertex blend's: a law's rail tilts by its
//! slope and its surface is the net's, so no sphere or bisector plane meets it tangentially
//! (research 80 `BL17c`). Blends of both convexities whose rails cross across a cusp before
//! the corner are [`CornerRoute::RailsCross`], refused by that cause.
//!
//! **Setbacks.** For a corner of plane rounds on line edges, each round's rail lies
//! `r cot(φ/2)` into each face (`φ` the wedge the round sits in). On a face between round `i`
//! and edge `j` (a round or a sharp edge, whose rail is zero) at angle `θ`, the least
//! distance along `i` at which `i`'s section clears `j`'s rail is
//! `(rail_j + rail_i cos θ) / sin θ`; the default is `max(1.5 r, least + r/4)`, the
//! distances measured on the app's three-edge corners (research 80, `BL21`). An asked
//! [`SetBack`] overrides the default and is refused below the least, and past the edge's
//! room: its length less the far end's claim (the setback asked there, else the far corner's
//! own least, where its rails cut the round) and a margin of a thousand edge tolerances.
//!
//! Any size the trace takes has rails at the wedge (`BL17c`): a ball's `r cot(φ/2)` (any
//! section of radius `r`), a chord width's `w / 2 sin(φ/2)`, a chamfer's own setbacks per
//! face. A linear law's rail is a straight line `ρ(x) = α + β x` in each face, and the rails
//! of `i` and `j` meet where `x (sin θ - β_i cos θ - β_j cos θ - β_i β_j sin θ) =
//! α_j + α_i cos θ + β_j α_i sin θ`, closed form; rails that run apart never clear
//! ([`SetbackError::NeverClears`]), and a law that is not linear has no straight rail
//! ([`SetbackError::LawNotLinear`]). The default's `r` is the round's radius at the vertex.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub(crate) mod curved;
mod quadric_ball;
mod support_ball;
mod swept;

use core::f64::consts::FRAC_PI_2;
use core::fmt;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, ShellId, VertexId};
use scx_curve::{Circle, Curve, Curve2, Ellipse, Line};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::SsiError;
use scx_surface::blend::{ExactRound, Measure, NetFit, Section};
use scx_surface::{
    Aim, PcurveError, Plane, Sphere, Surface, SurfaceError, curve_surface_gap, pcurve_of,
};

pub use swept::SweptRefusal;
pub(crate) use swept::swept_turn;

use crate::mixed::MixedError;
use crate::rib_march::Miss;
use crate::size::{Chamfer, Size, SizeError};
use crate::{
    Bend, BlendAsk, BlendFace, Corner, CornerKind, EndKind, FaceEnd, FaceRail, JoinKind, Plan, Rib,
};
use crate::{Run, TraceEnd, TraceError};

/// How a turn of two rounds is built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TurnKind {
    /// The two rounds meet on their bisector plane; two chords or chamfers, on the line their
    /// planes meet in (row `BL15`).
    Mitre,
    /// The two rounds end apart, each on its own free cap square to its edge, the caps
    /// meeting on the one edge their supports share at the vertex: an opening in their
    /// shared floor starts at the vertex (row `BL38b`, the pin's separate ends).
    Apart,
    /// Two equal rounds end on their sections through the sharp side edge, and the corner
    /// is the end section revolved about that edge: a horn torus G1 to both rounds and to
    /// their shared face (row `PT8b`, the pin's Swept turn; [`TurnChoice`]).
    Swept,
}

impl fmt::Display for TurnKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Mitre => "a mitre turn",
            Self::Apart => "a turn of rounds ending apart",
            Self::Swept => "a swept turn",
        })
    }
}

/// How a turn of two rounds is asked to be built (the pin's `TurnChoice`, row `PT8b`).
///
/// The default is [`TurnChoice::Auto`] (row `PF505`), the rolling ball's corner: where the
/// side edge and the rounds differ in convexity (a convex top's rounds across an L prism's
/// concave upright edge, a boss base's concave rounds about its convex upright edge) the ball
/// swings round the edge and the corner is the swept turn's horn torus, which the mitre on
/// the bisector plane misses (gouging past the ball, or filling short of it). Where they
/// agree no ball passes the edge and the mitre is the corner. The pin's default is the
/// mitre everywhere.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum TurnChoice {
    /// The mitre, or whatever closed form or fill the turn routes to without the choice.
    Mitre,
    /// The swept turn ([`TurnKind::Swept`]); a turn it does not build is refused by why
    /// ([`SweptRefusal`]).
    Swept,
    /// The swept turn where it is built, else as [`TurnChoice::Mitre`] (the default).
    #[default]
    Auto,
}

/// How three or more chords or chamfers meeting at a corner are built (rows `BL15`,
/// `BL22`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ChamferCorner {
    /// Each chamfer's plane runs on until it meets the others: the corner is the polyhedron
    /// the chamfers' planes cut, each face ending on a chain of ridges with its neighbours
    /// (one apex for three, row `BL22` for any number).
    #[default]
    Mitre,
    /// The plane through the points where the chamfers' rails cross on the supports: a
    /// polygon at the corner, each chamfer ending on one straight edge of it. Four or more
    /// chamfers take it only where their crossings lie on one plane.
    Facet,
}

/// The event a corner is, as its builder names it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerEvent {
    /// One chain ends.
    End(EndKind),
    /// Two faces of one chain, or two chains running on into each other.
    Join(JoinKind),
    /// Two rounds of one convexity turn at a vertex with one sharp edge.
    Turn(TurnKind),
    /// Three rounds of one convexity meet at a ball: three equal rounds on a sphere, or two
    /// equal rounds and a larger one square to both on a torus (a suitcase corner, row
    /// `BL13`); or four or more equal rounds whose supports one ball touches, on its sphere
    /// (row `BL29b`; where none does, the corner splits and is refused, row `BL29c`). The
    /// one builder reads which from the rounds' radii.
    Ball,
    /// Rounds of both convexities meet: built concave first (row `BL11`).
    Mixed,
    /// Three or more chords or chamfers meet on the plane through their rails' crossings
    /// ([`ChamferCorner::Facet`], rows `BL15`, `BL22`).
    Facet,
    /// Three or more chords or chamfers run on until their planes meet
    /// ([`ChamferCorner::Mitre`], row `BL22`).
    Apex,
    /// Rounds meet where no closed form takes them: the vertex blend's.
    Setback,
    /// A chain's round runs into a corner cylinder tighter than its ball: the flanks end on
    /// planes through the arc's ends and one patch bridges the arc (row `PF102`, the `tight`
    /// module docs).
    Bridge,
}

impl fmt::Display for CornerEvent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::End(end) => write!(f, "{end}"),
            Self::Join(join) => write!(f, "{join}"),
            Self::Turn(turn) => write!(f, "{turn}"),
            Self::Ball => f.write_str("a ball corner of equal rounds"),
            Self::Mixed => f.write_str("a meeting of a convex and a concave round"),
            Self::Facet => f.write_str("a facet corner of chords or chamfers"),
            Self::Apex => f.write_str("an apex corner of chords or chamfers"),
            Self::Setback => f.write_str("a corner no closed form takes"),
            Self::Bridge => f.write_str("a round bridged over a tighter corner cylinder"),
        }
    }
}

/// Why a corner goes to the vertex blend.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SetbackWhy {
    /// The rounds are of different sizes.
    UnequalSizes,
    /// A round is not between two planes along a line.
    NotPlanar,
    /// The vertex has more edges than the closed form takes.
    Crowded,
    /// A setback was asked at the corner ([`BlendOptions::setbacks`]).
    AskedSetback,
    /// Rounds of both convexities meet.
    MixedConvexity,
    /// The end face does not cut both rails: the round's end needs a cap.
    CapNeedsFill,
    /// A round's size is not one radius: a chord width, or a law varying along the edge
    /// (research 80 `BL17c`). Its rail tilts or its radius follows the wedge, so neither the
    /// sphere nor the mitre's bisector plane meets it tangentially.
    SizeNotRadius,
    /// A round's section is not a circle (Smooth or Conic): its surface is the net's, with
    /// no closed form for a sphere or a plane to meet (research 80 `BL17c`); or a chord or
    /// chamfer meets a round, whose ball no plane face meets tangentially (row `BL15`).
    Section,
    /// Two equal rounds `r` meet a larger round `R` square to both, but `R < 2 r`: the torus
    /// the small ball sweeps about the large round's axis would be a spindle torus, whose
    /// tube crosses the axis (row `BL13`).
    SpindleTorus,
}

impl fmt::Display for SetbackWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::UnequalSizes => "the rounds are of different sizes",
            Self::NotPlanar => "a round is not between two planes along a line",
            Self::Crowded => "the vertex has more edges than the closed form takes",
            Self::AskedSetback => "a setback was asked at the corner",
            Self::MixedConvexity => "rounds of both convexities meet",
            Self::CapNeedsFill => "the end face does not cut both rails",
            Self::SizeNotRadius => "a round's size is not one radius",
            Self::Section => "a round's section is not a circle",
            Self::SpindleTorus => "the torus of the small ball would be a spindle torus",
        })
    }
}

/// What the vertex blend falls back on where it refuses a corner.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Fallback {
    /// Round the concave edges first, then the convex ones on the result: each pass's
    /// corners are of one convexity.
    ConcaveFirst {
        /// The concave rounds, first.
        concave: Vec<EdgeId>,
        /// The convex rounds, after.
        convex: Vec<EdgeId>,
    },
}

/// Which builder takes a corner ([`classify`]).
#[derive(Debug, Clone, PartialEq)]
pub enum CornerRoute {
    /// [`blend`](crate::blend) builds it, in closed form.
    Built(CornerEvent),
    /// The vertex blend fills it (row `BL14d`), from the setbacks ([`setbacks`]).
    ViaSetback {
        /// The event.
        event: CornerEvent,
        /// Why no closed form takes it.
        why: SetbackWhy,
        /// What the fill falls back on where it refuses the corner.
        fallback: Option<Fallback>,
    },
    /// Two blends of opposite convexity that leave the vertex along one tangent, so their
    /// common face closes to a cusp there and their rails cross on it before the vertex
    /// (the tangent peg's front edge and concave arc, research 80 "`BL35j` as built"). Their
    /// corner is the pin's Mixed corner of two Coons patches, which nothing here builds
    /// with a certificate yet: refused as
    /// [`InsertError::RailsCross`](crate::InsertError::RailsCross).
    RailsCross {
        /// The two blended edges, as the plan lists them.
        edges: [EdgeId; 2],
    },
    /// Two rounds of opposite convexity and one unblended edge at the vertex: the pin's 3x2
    /// mixed corner (`fillet_corner::topology::mixed_3x2`, row `PT11e`). One round crosses
    /// the other's rail on their common face, the other runs on past it to the unblended
    /// edge's extension, and one plane face through the unblended edge closes the corner
    /// ([`crate::mixed::three_two`]).
    ThreeTwo {
        /// The two blended edges, as the plan lists them.
        edges: [EdgeId; 2],
    },
    /// Every edge at the vertex rounded, of both convexities, where the wrap of the two-pass
    /// blend (row `BL32`) cannot take the corner (row `PT67f`): the pin's concave N x N corner
    /// (`FilletCornerKind::ConcaveNByN`; `fillet_corner::topology::concave_nxn` and the
    /// default corner patch), blended in one pass with all the rounds (row `PT67g'a`).
    /// Its corner face is one tangent Coons patch (rows `PT67g'b1`, `PT67g'b2`,
    /// `crate::mixed::concave_nxn`).
    ConcaveNxN,
    /// A swept turn asked ([`TurnChoice::Swept`]) where it is not built, by why (row
    /// `PT8b`): refused as [`InsertError::TurnRefused`](crate::InsertError::TurnRefused).
    TurnRefused(SweptRefusal),
    /// Another row builds it, without a setback.
    Unsupported {
        /// The event.
        event: CornerEvent,
        /// The row that builds it.
        row: &'static str,
    },
}

/// A setback asked along one round.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SetBack {
    /// The round's edge.
    pub edge: EdgeId,
    /// The corner it is asked at; `None` for both ends.
    pub vertex: Option<VertexId>,
    /// The distance from the vertex along the edge.
    pub distance: Length,
}

/// The choices [`blend_with`](crate::blend_with) takes besides the asks.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BlendOptions {
    /// Setbacks asked along single rounds, overriding the default at their corners. A corner
    /// with one goes to the vertex blend.
    pub setbacks: Vec<SetBack>,
    /// What a net face's spans may spend (row BL26): exact, reduce or taper, the caller's
    /// choice, with no retry. An exact round (a cylinder or a torus) has no net and is
    /// the same under every fit. A Gⁿ section asked with reduce or taper answers
    /// [`GeomError::Net`](crate::GeomError::Net) naming
    /// [`NetError::ContactNeedsExact`](scx_surface::blend::NetError::ContactNeedsExact).
    pub fit: NetFit,
    /// How three or more chords or chamfers meet at a corner (rows `BL15`, `BL22`).
    pub chamfer_corner: ChamferCorner,
    /// How a turn of two rounds is built (row `PT8b`).
    pub turn: TurnChoice,
}

impl BlendOptions {
    pub(crate) fn asked(&self, edge: EdgeId, v: VertexId) -> Option<Length> {
        self.setbacks
            .iter()
            .find(|s| s.edge == edge && s.vertex.is_none_or(|x| x == v))
            .map(|s| s.distance)
    }
}

/// Whether every edge of `blended` is a line by [`crate::flat::line_of`]: a corner BL60
/// puts on its planes first (`flat::corner_flats`), not on its nets.
pub(crate) fn all_lines(body: &Brep, blended: &[EdgeId]) -> bool {
    let tol = body.resolution().approx().mm();
    blended.iter().all(|&e| {
        body.edge(e).is_some_and(|edge| match edge.shape() {
            EdgeShape::Curve { curve, interval } => {
                crate::flat::line_of(curve, *interval, tol).is_some()
            }
            EdgeShape::Collapsed => false,
        })
    })
}

/// Routes `corner` of `plan` (planned from `asks` on `body`) to the builder that takes it.
/// Total: every corner gets a route, read from the plan and the body.
#[must_use]
pub fn classify(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> CornerRoute {
    let v = corner.vertex();
    let blended = corner.blended();
    let via = |event, why| CornerRoute::ViaSetback {
        event,
        why,
        fallback: None,
    };
    // equal rounds, or a ball's suitcase (only read where the sizes differ)
    let sizes = |event: CornerEvent| {
        if equal_sizes(plan, asks, blended) {
            Ok(())
        } else if event == CornerEvent::Ball {
            suitcase(body, plan, asks, corner).map(|_| ())
        } else {
            Err(SetbackWhy::UnequalSizes)
        }
    };
    // plane rounds; at a turn, also a cylinder and a torus on one plane support (row `BL54d`)
    // a turn of two net rounds whose side rails leave at one point (row BL61): the pin's
    // two-fillet mitre, the nets' intersection ([`crate::turn::net_mitre`]); not where every
    // blended edge is a line, which BL60 puts on its planes first (`flat::corner_flats`)
    // a turn of two cylinder rounds whose side rails leave apart (row BL64a): the pin's
    // side-face turn ([`side_turn`])
    // a turn of two analytic rounds on one curved support (row NP1): the pin's two-fillet
    // mitre, marched, its side rails leaving at one point or a cylinder cut by the other's
    // plane side face ([`crate::turn::exact_turn`])
    let lines = || all_lines(body, blended);
    // a ball of three rounds beside planes, cylinders, cones and spheres (row PF898): the
    // pin's `classify_ball` ([`quadric_ball`])
    let planar = |event: CornerEvent, sharp: usize| {
        blended.iter().all(|&e| plane_round(body, e))
            || (event == CornerEvent::Ball && quadric_ball::takes(body, plan, asks, corner))
            || (matches!(event, CornerEvent::Turn(_))
                && sharp == 1
                && (crate::turn::plane_turn(body, plan, corner)
                    || (!lines() && crate::turn::closes(body, plan, corner))
                    || crate::turn::side_face_turn(body, plan, corner)
                    || crate::turn::exact_turn(body, plan, corner)))
    };
    // the closed forms' conditions, in the order they are refused
    let closed = |event: CornerEvent, sharp: usize| {
        let ask = |e: EdgeId| ask_of(plan, asks, e);
        let chords = blended
            .iter()
            .filter(|&&e| ask(e).is_some_and(|a| a.section == Section::Chord))
            .count();
        if chords > 0 && chords == blended.len() {
            // chords and chamfers alone: plane faces, a corner of their own
            chord_corner(body, plan, asks, corner, opts)
        } else if chords > 0 {
            // a chord meeting rounds: no sphere or bisector plane meets both tangentially
            via(event, SetbackWhy::Section)
        } else if blended
            .iter()
            .any(|&e| ask(e).is_some_and(|a| a.size.radius().is_none()))
        {
            via(event, SetbackWhy::SizeNotRadius)
        } else if !blended.iter().all(|&e| ball_round(plan, asks, e)) {
            via(event, SetbackWhy::Section)
        } else if blended.iter().any(|&e| opts.asked(e, v).is_some())
            // at a turn, a setback asked on its sharp edge too (row `PF933`): the pin refuses
            // it, and scx keeps the setback and its fill where one is asked
            || (matches!(event, CornerEvent::Turn(_))
                && corner.others().iter().any(|&e| opts.asked(e, v).is_some()))
        {
            via(event, SetbackWhy::AskedSetback)
        } else if let Err(why) = sizes(event)
            // a turn crosses a sharp edge, so not every edge at the vertex is blended: the pin
            // sets none back (`classify_setback`) and mitres it, whatever the radii (row `PF933`)
            && !matches!(event, CornerEvent::Turn(_))
        {
            via(event, why)
        } else if !planar(event, sharp) {
            via(event, SetbackWhy::NotPlanar)
        } else if corner.others().len() != sharp
            // a turn of two rounds crossed by its two other edges (row PF35)
            && !(sharp == 1 && crate::turn::crossed(body, corner))
        {
            via(event, SetbackWhy::Crowded)
        } else {
            CornerRoute::Built(event)
        }
    };
    match corner.kind() {
        CornerKind::End(EndKind::OnEndFace) => {
            let event = CornerEvent::End(EndKind::OnEndFace);
            let supports = |e: &EdgeId| -> Option<[FaceId; 2]> {
                let faces: Vec<FaceId> = body.edge(*e)?.fins().map(|f| f.face).collect();
                faces.try_into().ok()
            };
            // two end faces (row BL14h): the round is cut by each, the geometry step's
            let two = match blended {
                [e] => supports(e)
                    .and_then(|s| two_end_faces(body, corner.others(), s))
                    .is_some(),
                _ => false,
            };
            // a crowded end whose sides are lines through the feet: the free cap (row BL14i)
            let free = || match blended {
                [e] => {
                    ball_round(plan, asks, *e)
                        && matches!(crate::free_cap::free_cap(body, plan, v, *e), Ok(Some(_)))
                }
                _ => false,
            };
            // faces between two end faces, the end on one's plane, built or refused by that
            // face in the geometry step (row PF976)
            let plane = || match blended {
                [e] => {
                    corner.others().len() > 3 && crate::free_cap::on_end_plane(body, plan, v, *e)
                }
                _ => false,
            };
            if corner.others().len() == 2 || two || plane() || free() {
                CornerRoute::Built(event)
            } else {
                via(event, SetbackWhy::Crowded)
            }
        }
        CornerKind::End(kind @ EndKind::AtSmooth { .. }) => {
            let event = CornerEvent::End(kind);
            // the edge run on into shares a face with the round's (the plan's, row PF982):
            // the cap at the vertex
            match blended {
                [e] if smooth_cap(body, plan, v, *e).is_some_and(|c| spokes_hold(body, &c))
                    && join_read(body, plan, v, *e) =>
                {
                    CornerRoute::Built(event)
                }
                _ => CornerRoute::Unsupported { event, row: "BL10" },
            }
        }
        // rounds that vanish at a tangent vertex (research 80 `BL52d`, `BL52e`): each closes
        // to one point, a collapsed rib between its rails; where two vanish there, all four
        // rails meet at that one vertex
        CornerKind::End(kind @ EndKind::Vanishes) => CornerRoute::Built(CornerEvent::End(kind)),
        // a run-out end at one end face (row BL35, crate::runout): that face's cut
        CornerKind::End(kind @ EndKind::RunsOut) => {
            let event = CornerEvent::End(kind);
            match blended {
                [e] if crate::runout::end_face(body, plan, v, *e).is_some() => {
                    CornerRoute::Built(event)
                }
                // no end face cuts it, but a plane cap through the vertex closes it (pin
                // `blend_corner::end`, row PT6): the smooth vertex's cap (row BL10)
                [e] if ball_round(plan, asks, *e) && runout_cap(body, plan, v, *e).is_some() => {
                    CornerRoute::Built(event)
                }
                _ => CornerRoute::Unsupported { event, row: "BL10" },
            }
        }
        // the plan bridges an arc only where every check of the closed form holds
        CornerKind::Bridge => CornerRoute::Built(CornerEvent::Bridge),
        CornerKind::Join(JoinKind::Plain) => CornerRoute::Built(CornerEvent::Join(JoinKind::Plain)),
        CornerKind::Join(JoinKind::Unequal) => via(
            CornerEvent::Join(JoinKind::Unequal),
            SetbackWhy::UnequalSizes,
        ),
        CornerKind::Join(JoinKind::Cliff) => {
            let event = CornerEvent::Join(JoinKind::Cliff);
            // two equal ball rounds between planes along lines, a tangent cliff or square
            // cliffs (crate::cliff), else the row's (no setback: a cliff is no corner of rounds)
            let rounds = blended
                .iter()
                .all(|&e| ball_round(plan, asks, e) && plane_round(body, e));
            if (rounds && equal_sizes(plan, asks, blended) && plane_cliff(body, plan, corner))
                || crate::cliff::tangent(body, plan, corner)
                || crate::cliff::square(body, plan, corner)
            {
                CornerRoute::Built(event)
            } else {
                CornerRoute::Unsupported { event, row: "BL12" }
            }
        }
        // two rounds that end apart, each on its own free cap (row BL38b): only where no
        // closed form takes the turn, as a crowded one
        // the swept turn where it is asked and built (row PT8b); refused by why where it is
        // asked alone, else the turn's other routes (the pin's Auto)
        CornerKind::Turn => match (
            opts.turn,
            (opts.turn != TurnChoice::Mitre).then(|| swept::classify(body, plan, asks, corner)),
        ) {
            (_, Some(Ok(()))) => CornerRoute::Built(CornerEvent::Turn(TurnKind::Swept)),
            (TurnChoice::Swept, Some(Err(why))) => CornerRoute::TurnRefused(why),
            _ => match closed(CornerEvent::Turn(TurnKind::Mitre), 1) {
                CornerRoute::ViaSetback {
                    why: SetbackWhy::Crowded,
                    ..
                } if blended.iter().all(|&e| ball_round(plan, asks, e))
                    && crate::free_cap::two_caps(body, plan, v).is_some() =>
                {
                    CornerRoute::Built(CornerEvent::Turn(TurnKind::Apart))
                }
                route => route,
            },
        },
        // three equal convex rounds beside a straight tangent seam of a plane into a cylinder
        // (row `PF2`, #19092): the pin's support change ([`support_ball`]), a torus about the
        // cylinder's axis and a sphere
        CornerKind::Meet { bend: Some(_) }
            if blended.len() == 3 && support_ball::takes(body, plan, asks, corner) =>
        {
            CornerRoute::Built(CornerEvent::Ball)
        }
        CornerKind::Meet { bend: Some(_) } if blended.len() == 3 => closed(CornerEvent::Ball, 0),
        CornerKind::Meet { bend: Some(_) } if all_chords(plan, asks, blended) => {
            chord_corner(body, plan, asks, corner, opts)
        }
        // four or more equal plane rounds and no other edge (row BL29b): one ball where the
        // planes `r` inside the faces meet in one point; four whose planes meet on one short
        // ridge instead, two balls and a round along it (row BL29c); else the corner splits
        // further and is refused (BL29c)
        CornerKind::Meet { bend: Some(_) }
            if blended.len() >= 4
                && closed(CornerEvent::Ball, 0) == CornerRoute::Built(CornerEvent::Ball)
                && let Some(apex) = apex_of(body, plan, asks, corner) =>
        {
            match apex {
                Apex::One | Apex::Ridge(_) => CornerRoute::Built(CornerEvent::Ball),
                Apex::Split => CornerRoute::Unsupported {
                    event: CornerEvent::Ball,
                    row: "BL29c",
                },
            }
        }
        CornerKind::Meet { bend: Some(_) } => via(CornerEvent::Setback, SetbackWhy::Crowded),
        // three chamfers of both convexities mitred, alone at the vertex (row BL22b, the
        // pin's #23136 mitre): the pair's planes run on over the odd one's wedge until all
        // three meet in one point ([`mixed_ends`])
        CornerKind::Meet { bend: None }
            if blended.len() == 3
                && corner.others().is_empty()
                && all_chords(plan, asks, blended)
                && opts.chamfer_corner == ChamferCorner::Mitre =>
        {
            chord_corner(body, plan, asks, corner, opts)
        }
        // the rest of three or more chamfers of both convexities: a facet the pin refuses,
        // four or more it declines, an unblended edge besides (row BL22b)
        CornerKind::Mixed | CornerKind::Meet { bend: None }
            if blended.len() >= 3 && all_chords(plan, asks, blended) =>
        {
            CornerRoute::Unsupported {
                event: CornerEvent::Mixed,
                row: "BL22b",
            }
        }
        // blends of both convexities that continue each other across a cusp, one running
        // out: their rails cross before the corner (research 80 "`BL35j` as built")
        CornerKind::Mixed | CornerKind::Meet { bend: None }
            if let Some(edges) = crate::runout::rails_cross(body, plan, v, blended) =>
        {
            CornerRoute::RailsCross { edges }
        }
        // two rounds of opposite convexity and one unblended edge (row PT11e): the pin's 3x2
        // mixed corner, one plane face through the unblended edge
        // ([`crate::mixed::three_two`])
        CornerKind::Mixed
            if corner.others().len() == 1
                && let [a, b] = *blended
                && ball_round(plan, asks, a)
                && ball_round(plan, asks, b) =>
        {
            CornerRoute::ThreeTwo { edges: [a, b] }
        }
        // curvature-continuous rounds of both convexities along every edge there, lines between
        // planes: set back, in one pass (the pin's `blend_corner::setback::classify_setback`,
        // its `mixed` with the fill of order 2)
        CornerKind::Meet { bend: None } if smooth_mixed(body, plan, asks, corner) => {
            via(CornerEvent::Setback, SetbackWhy::Section)
        }
        // concave rounds first, then the convex ones on that body (row BL11)
        CornerKind::Mixed | CornerKind::Meet { bend: None } => {
            CornerRoute::Built(CornerEvent::Mixed)
        }
    }
}

/// Whether `corner` is of both convexities and every edge there, three or more, carries a
/// round of a Gⁿ section along a line between planes, each of a constant radius.
pub(crate) fn smooth_mixed(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) && smooth_rounds(plan, asks, corner, |e| plane_round(body, e))
}

/// Whether every edge at `corner`, three or more, carries a round of a Gⁿ section along a
/// line between planes, each of a constant radius, of one convexity or both: the corners the
/// order-2 fill between planes takes (PF911; the pin's `fill_hole_with` at order 2, no face
/// curved).
pub(crate) fn smooth_planar(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let tol = body.resolution().approx().mm();
    smooth_rounds(plan, asks, corner, |e| straight_plane_round(body, e, tol))
}

/// Whether `corner` is a meeting of three or more rounds and nothing else, each of a Gⁿ
/// section (of any order and fullness: the pin's one kind, `SM_FSG_BLEND_CURVE`, whatever its
/// sections' own; `classify_setback`, PF1005) and a constant radius, each on an edge that
/// `between_planes`.
fn smooth_rounds(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    between_planes: impl Fn(EdgeId) -> bool,
) -> bool {
    let blended = corner.blended();
    matches!(corner.kind(), CornerKind::Mixed | CornerKind::Meet { .. })
        && corner.others().is_empty()
        && blended.len() >= 3
        && blended.iter().all(|&e| {
            ask_of(plan, asks, e).is_some_and(|a| {
                a.size.radius().is_some() && matches!(a.section, Section::Smooth { .. })
            }) && between_planes(e)
        })
}

/// [`plane_round`], the edge straight as [`crate::flat::line_of`] proves it within `tol`: a
/// recorded body's straight edge may be a NURBS curve of degree 1.
fn straight_plane_round(body: &Brep, e: EdgeId, tol: f64) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    let fins: Vec<_> = edge.fins().collect();
    crate::flat::line_of(curve, *interval, tol).is_some()
        && fins.len() == 2
        && fins.iter().all(|f| {
            body.face(f.face)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        })
}

/// Whether `corner` is the pin's concave N x N corner (`SmFilletCorner::Create`, its
/// `FilletCornerKind::ConcaveNByN`): three or more edges at the vertex, every one blended,
/// of both convexities, not all chamfers (the pin's chamfer corner is its convex one).
pub(crate) fn concave_nxn(plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    matches!(
        corner.kind(),
        CornerKind::Mixed | CornerKind::Meet { bend: None }
    ) && corner.others().is_empty()
        && corner.blended().len() >= 3
        && !all_chords(plan, asks, corner.blended())
}

/// The sine of the pin's fillet tangency, 10 degrees (`edge_refusals::DEFAULT_TANGENCY`),
/// which its Mixed corner ([`mixed_rounds`]) and its End at a smooth vertex (the crease trim's
/// `smooth`) read.
pub(crate) const PIN_TANGENCY_SIN: f64 = 0.173_648_177_666_930_35;

/// The ring of a corner where a convex and a concave blend meet (the pin's `mixed_ring`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct MixedRing {
    /// `B1`'s edge, between `T` and `f1`.
    pub(crate) convex: EdgeId,
    /// `B2`'s edge, between `T` and `f2`.
    pub(crate) concave: EdgeId,
    /// `T`'s other face at each: `B1`'s and `B2`'s.
    pub(crate) f1: FaceId,
    pub(crate) f2: FaceId,
    /// The unblended edge on `f1`.
    pub(crate) seam: EdgeId,
    /// Of four edges, the unblended edge on `f2`, with one face between it and the seam.
    pub(crate) beyond: Option<EdgeId>,
}

/// The ring at `corner`: two blends of opposite convexity, not both chamfers, with a common
/// plane face `T`, and an unblended seam between their other faces; or, of four edges, the
/// seam on the convex blend's other face and an edge beyond it on the concave blend's, with
/// one face between them. `None` for any other corner. Work: topology.
pub(crate) fn mixed_ring(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<MixedRing> {
    let (CornerKind::Mixed, &[a, b]) = (corner.kind(), corner.blended()) else {
        return None;
    };
    if all_chords(plan, asks, corner.blended()) {
        return None;
    }
    let (convex, concave) = match (bend_of(plan, a), bend_of(plan, b)) {
        (Some(Bend::Convex), Some(Bend::Concave)) => (a, b),
        (Some(Bend::Concave), Some(Bend::Convex)) => (b, a),
        _ => return None,
    };
    let faces = |e: EdgeId| -> Option<[FaceId; 2]> {
        let fins: Vec<_> = body.edge(e)?.fins().collect();
        match fins.as_slice() {
            [f, g] if f.face != g.face => Some([f.face, g.face]),
            _ => None,
        }
    };
    let (fx, fc) = (faces(convex)?, faces(concave)?);
    // T: the blends' common face, a plane
    let t = fx.iter().copied().find(|f| fc.contains(f))?;
    if !matches!(body.face(t)?.surface(), Surface::Plane(_)) {
        return None;
    }
    let other = |fs: [FaceId; 2], not: FaceId| match fs {
        [f, g] if f == not => Some(g),
        [f, g] if g == not => Some(f),
        _ => None,
    };
    let (f1, f2) = (other(fx, t)?, other(fc, t)?);
    if f1 == f2 {
        return None;
    }
    // which unblended edge is the seam
    let (seam, beyond) = match *corner.others() {
        [seam] => {
            let fs = faces(seam)?;
            (fs.contains(&f1) && fs.contains(&f2)).then_some((seam, None))?
        }
        [x, y] => [(x, y), (y, x)].into_iter().find_map(|(seam, beyond)| {
            let (sf, bf) = (faces(seam)?, faces(beyond)?);
            let between = other(sf, f1)?;
            (between != t && other(bf, f2) == Some(between)).then_some((seam, Some(beyond)))
        })?,
        _ => return None,
    };
    Some(MixedRing {
        convex,
        concave,
        f1,
        f2,
        seam,
        beyond,
    })
}

/// The two blended edges of `corner` where it is the pin's Mixed corner of rounds (row
/// `PT15f`; the pin's `blend::blend_corner::mixed::classify_mixed` and its session refusal,
/// #22151): a [`MixedRing`] whose blends are tangent to each other at the vertex, with a
/// straight seam tangent there, and of four edges its line run on past the vertex (the edge
/// beyond, also straight and tangent there). The pin refuses that corner before it
/// builds either round (`MIXED_ROUNDS_NOT_BUILT`). `None` where any test of the shape fails.
///
/// Work: topology, one leaving tangent per edge, the seam's (and the edge beyond's) faces
/// read at the vertex, and a line test of each.
///
/// # Errors
///
/// A spent budget or a stop while the faces are read.
pub(crate) fn mixed_rounds(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<MixedRing>, crate::InsertError> {
    let v = corner.vertex();
    let Some(ring) = mixed_ring(body, plan, asks, corner) else {
        return Ok(None);
    };
    // G1 at the vertex: the blended edges leave it along one tangent, in either sense (the
    // pin's `test_g1_continuity`)
    let leave = |e: EdgeId| crate::runout::leaving(body, e, v);
    let parallel = |p: Vec3, q: Vec3| p.cross(q).length() <= PIN_TANGENCY_SIN;
    let (Some(lx), Some(lc)) = (leave(ring.convex), leave(ring.concave)) else {
        return Ok(None);
    };
    if !parallel(lx, lc) {
        return Ok(None);
    }
    for e in core::iter::once(ring.seam).chain(ring.beyond) {
        if !straight(body, e, tol) || !smooth_at(body, e, v, budget, stop)? {
            return Ok(None);
        }
    }
    if let Some(beyond) = ring.beyond {
        let (Some(down), Some(up)) = (leave(ring.seam), leave(beyond)) else {
            return Ok(None);
        };
        if down.dot(up) >= 0.0 || !parallel(down, up) {
            return Ok(None);
        }
    }
    Ok(Some(ring))
}

/// Whether edge `e` is a line, or a NURBS curve proved within `tol` of one
/// ([`crate::flat::line_of`]).
pub(crate) fn straight(body: &Brep, e: EdgeId, tol: f64) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    match edge.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } => true,
        EdgeShape::Curve {
            curve: c @ Curve::Nurbs(_),
            interval,
        } => crate::flat::line_of(c, *interval, tol).is_some(),
        _ => false,
    }
}

/// [`tangent_at`] for a blend's own refusals.
pub(crate) fn smooth_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, crate::InsertError> {
    tangent_at(body, e, v, budget, stop).map_err(|e| match e {
        TraceError::Exhausted(x) => x.into(),
        _ => crate::InsertError::Stopped,
    })
}

/// Whether edge `e`'s two faces meet tangentially at its end `v`, to the pin's tangency.
pub(crate) fn tangent_at(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(edge) = body.edge(e) else {
        return Ok(false);
    };
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Ok(false);
    };
    let t = if edge.start().id() == v {
        interval.min()
    } else {
        interval.max()
    };
    match crate::chain::read(body, e, t, budget, stop) {
        Ok(r) => {
            let [n0, n1] = r.n;
            Ok(n0.cross(n1).length() <= PIN_TANGENCY_SIN)
        }
        Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => Err(e),
        Err(_) => Ok(false),
    }
}

/// Whether every edge at the corner is blended by a chord or a chamfer.
fn all_chords(plan: &Plan, asks: &[BlendAsk], blended: &[EdgeId]) -> bool {
    !blended.is_empty()
        && blended
            .iter()
            .all(|&e| ask_of(plan, asks, e).is_some_and(|a| a.section == Section::Chord))
}

/// Routes a corner where chords and chamfers alone meet (rows `BL15`, `BL22`). Each is a
/// plane face between plane supports along a line edge, so the corner is a polyhedron's: two
/// at a turn mitre on the line their planes meet in, where both rails beside the sharp edge
/// reach it ([`chord_turn_reaches`]: at one point, or apart, where the
/// deeper is cut by the shallower one's side face, row `PT8`); three or more at a vertex of as many edges
/// take the facet through their rails' crossings where those lie on one plane
/// ([`ChamferCorner::Facet`]), or run on until their planes meet, each ending on its chain
/// of ridges ([`ChamferCorner::Mitre`], [`apex_ends`]). With a curved support the faces are
/// nets, cones or planes, and two at a turn whose side rails leave at one point
/// ([`crate::turn::chord_turn`]) mitre on the curve they meet in: two nets' (row `BL9n`) or
/// two analytic faces' (row `PF901`). An analytic face and a net that share no support, two of
/// their supports lying on one surface, end on the seam they share and a cut each
/// ([`crate::turn::stepped`], row `PF528`); on one curved support with their side rails
/// apart, the analytic one is cut by the net's side plane (row `PF962`). The rest (a turn on
/// curved supports whose rails reach the sharp edge apart, a law's ruled chord, three or more on curved supports, a crowded
/// vertex, skew crossings under the facet, a mitre whose ridges leave the vertex's cone) are
/// row `BL22b`'s, or the vertex blend's where a setback is asked.
fn chord_corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> CornerRoute {
    let v = corner.vertex();
    let blended = corner.blended();
    let (event, sharp) = match (corner.kind(), blended.len()) {
        (CornerKind::Turn, _) => (CornerEvent::Turn(TurnKind::Mitre), 1),
        (CornerKind::Meet { .. }, 3..) => match opts.chamfer_corner {
            ChamferCorner::Facet => (CornerEvent::Facet, 0),
            ChamferCorner::Mitre => (CornerEvent::Apex, 0),
        },
        _ => (CornerEvent::Setback, 0),
    };
    let later = CornerRoute::Unsupported {
        event,
        row: "BL22b",
    };
    let law = blended
        .iter()
        .any(|&e| ask_of(plan, asks, e).is_none_or(|a| matches!(a.size, Size::Law(_))));
    // a curved support: a turn of two nets or of two analytic faces ([`crate::turn`])
    let curved = || !blended.iter().all(|&e| plane_round(body, e));
    if blended.iter().any(|&e| opts.asked(e, v).is_some()) {
        CornerRoute::ViaSetback {
            event,
            why: SetbackWhy::AskedSetback,
            fallback: None,
        }
    } else if corner.kind() == CornerKind::Turn
        && corner.others().len() >= 2
        && !law
        && crate::free_cap::two_caps(body, plan, v).is_some()
    {
        // two chords or chamfers that end apart, each on its own free cap (row `BL38b`'s
        // separate ends, for chords: row `PT8`)
        CornerRoute::Built(CornerEvent::Turn(TurnKind::Apart))
    } else if corner.kind() == CornerKind::Turn
        && !law
        && curved()
        && crate::turn::stepped(body, plan, corner)
    {
        CornerRoute::Built(event)
    } else if event == CornerEvent::Setback
        || law
        || corner.others().len() != sharp
        || (if curved() {
            sharp != 1 || !crate::turn::chord_turn(body, plan, corner)
        } else {
            sharp == 1 && !chord_turn_reaches(body, plan, asks, corner)
        })
        // a chamfer as deep as its neighbours together (the facet lies along it, or beyond),
        // or four whose crossings lie on no one plane
        || (event == CornerEvent::Facet && facet_crossings(body, plan, asks, corner).is_none())
        || (event == CornerEvent::Apex && apex_route(body, plan, asks, corner).is_none())
    {
        later
    } else {
        CornerRoute::Built(event)
    }
}

/// A size scaled by `k`; `None` for a law, which has no one scale.
pub(crate) fn scaled_size(size: &Size, k: f64) -> Option<Size> {
    let by = |l: Length| Length::from_mm(l.mm() * k);
    match *size {
        Size::Radius(l) => Some(Size::Radius(by(l))),
        Size::ChordWidth(l) => Some(Size::ChordWidth(by(l))),
        Size::Chamfer(Chamfer::Equal(l)) => Some(Size::Chamfer(Chamfer::Equal(by(l)))),
        Size::Chamfer(Chamfer::Distances {
            first,
            second,
            along,
        }) => Some(Size::Chamfer(Chamfer::Distances {
            first: by(first),
            second: by(second),
            along,
        })),
        Size::Chamfer(Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        }) => Some(Size::Chamfer(Chamfer::DistanceAngle {
            distance: by(distance),
            angle,
            along,
        })),
        _ => None,
    }
}

/// The chamfer whose size is too large for a facet's or a mitre's corner (row `BL43`: the
/// mitre point of its planes would lie outside the corner), and the largest size it builds
/// at with the others held: the edge and that size's [`Size::scale`]. A refusal that names
/// where the corner closes instead of a corner no builder takes.
///
/// The corner is judged by [`chord_corner`] itself, one chamfer's size scaled at a time:
/// scanned down in sixteenths to the first scale it routes to [`CornerRoute::Built`], then
/// bisected to the build's edge (the closed form's tests are linear in the scale, so the
/// built scales are an interval). Where no scale of any one chamfer builds, the corner is
/// not refused for a size and `None` is answered; the least fit of the chamfers is the
/// one named. Called on a refusal only, never on a corner that builds.
pub(crate) fn too_large(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Option<(EdgeId, Length)> {
    let routes = |at: usize, size: Size| {
        let mut moved = asks.to_vec();
        moved.get_mut(at)?.size = size;
        Some(matches!(
            chord_corner(body, plan, &moved, corner, opts),
            CornerRoute::Built(_)
        ))
    };
    let mut best: Option<(f64, EdgeId, Length)> = None;
    for &e in corner.blended() {
        let at = planned_of(plan, e)?.ask();
        let size = &asks.get(at)?.size;
        let builds = |k: f64| scaled_size(size, k).and_then(|s| routes(at, s));
        let Some(k_ok) = (1..16)
            .map(|i| 1.0 - f64::from(i) / 16.0)
            .find(|&k| builds(k) == Some(true))
        else {
            continue;
        };
        let (mut lo, mut hi) = (k_ok, k_ok + 1.0 / 16.0);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if builds(mid) == Some(true) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        // the build's edge is where a mitre's ridge has no length: stand off it
        let fit = scaled_size(size, lo)?.scale();
        let fit = Length::from_mm((fit.mm() - 4.0 * body.resolution().approx().mm()).max(0.0));
        if best.is_none_or(|(k, _, _)| lo < k) {
            best = Some((lo, e, fit));
        }
    }
    best.map(|(_, e, fit)| (e, fit))
}

/// Whether two chords at a turn mitre: on each face beside the sharp edge, the chord's rail
/// `d` back from its edge, at angle `θ` to the sharp edge, reaches it `d / sin θ` from the
/// vertex. The mitre closes where both reach it at one point; where they reach it apart,
/// the deeper chord is cut by the shallower one's side face ([`chord_side_turn`], row
/// `PT8`). `false` where a rail misses the sharp edge.
fn chord_turn_reaches(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> bool {
    let v = corner.vertex();
    let ([a, b], [s]) = (corner.blended(), corner.others()) else {
        return false;
    };
    let Ok((us, beside_s)) = away(body, *s, v) else {
        return false;
    };
    let reach = |e: EdgeId| -> Option<f64> {
        let (ue, faces) = away(body, e, v).ok()?;
        let side = faces.into_iter().find(|f| beside_s.contains(f))?;
        let rails = rails_at(body, plan, asks, corner.blended(), e, v).ok()?;
        let [d, _] = rails.on(side)?;
        let sin = ue.cross(us).length();
        (sin > 1e-9).then(|| d / sin)
    };
    reach(*a).is_some() && reach(*b).is_some()
}

/// The points where the chords' rails at `corner` cross, one per support, where the facet
/// through them crosses each chord: they lie on one plane (to the body's resolution; three
/// always do), and every chord's edge runs through it to the same side, so each chord ends on
/// a proper side of the polygon. `None` where the facet lies along a chord or tilts past it
/// (one chamfer as deep as its two neighbours together, on a cube corner), or where four or
/// more crossings are skew.
fn facet_crossings(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Option<Vec<Point3>> {
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body.vertex(v)?.point();
    let mut cross: Vec<(FaceId, Point3)> = Vec::with_capacity(blended.len());
    let mut dirs = Vec::with_capacity(blended.len());
    for &e in blended {
        let (a, faces) = away(body, e, v).ok()?;
        dirs.push(a);
        let mine = rails_at(body, plan, asks, blended, e, v).ok()?;
        for face in faces {
            if cross.iter().any(|(f, _)| *f == face) {
                continue;
            }
            let j = beside(body, face, e, v).ok()?;
            let (b, _) = away(body, j, v).ok()?;
            let theirs = rails_at(body, plan, asks, blended, j, v).ok()?;
            let ([di, _], [dj, _]) = (mine.on(face)?, theirs.on(face)?);
            let (cos, sin) = (a.dot(b), a.cross(b).length());
            if !(sin > 1e-9) {
                return None;
            }
            let w = (b - a * cos).normalized()?.as_vec();
            cross.push((face, at + a * ((dj + di * cos) / sin) + w * di));
        }
    }
    let points: Vec<Point3> = cross.into_iter().map(|(_, p)| p).collect();
    let (_, n, gap) = plane_through(&points)?;
    if !(gap <= body.resolution().approx().mm()) {
        return None;
    }
    let ups: Vec<f64> = dirs.iter().map(|d| d.dot(n)).collect();
    let one_side = ups.iter().all(|u| *u > 1e-9) || ups.iter().all(|u| *u < -1e-9);
    one_side.then_some(points)
}

/// The plane through `points` (three or more): through the first, its normal from the
/// farthest point and the one farthest off their line; with the largest distance of any
/// point off it. `None` where the points lie on one line.
fn plane_through(points: &[Point3]) -> Option<(Point3, Vec3, f64)> {
    let &x0 = points.first()?;
    let far = |key: &dyn Fn(Point3) -> f64| {
        points
            .iter()
            .copied()
            .max_by(|a, b| key(*a).total_cmp(&key(*b)))
    };
    let x1 = far(&|p| (p - x0).length())?;
    let x2 = far(&|p| (x1 - x0).cross(p - x0).length())?;
    let n = (x1 - x0).cross(x2 - x0).normalized()?.as_vec();
    let gap = points
        .iter()
        .fold(0.0_f64, |m, p| m.max(n.dot(*p - x0).abs()));
    Some((x0, n, gap))
}

/// One chamfer at a mitred corner: its edge's direction away from the vertex, its plane
/// (a point and the normal), and its two rails, each a support and a point on the rail's
/// line, which runs along `dir`.
#[derive(Debug, Clone, Copy)]
struct Strip {
    dir: Vec3,
    plane: (Point3, Vec3),
    rails: [(FaceId, Point3); 2],
}

/// The label of a side of a chamfer's polygon as the other planes clip it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    Rail(usize),
    Far,
    Back,
    Ridge(usize),
}

/// The chamfers' ends at a mitred corner ([`apex_ends`]): the ridges' end points, and per
/// chamfer the chain of point indices from its rail 0's end to its rail 1's, with the
/// chamfer across each ridge.
#[derive(Debug, Clone, PartialEq)]
struct ApexEnds {
    points: Vec<Point3>,
    chains: Vec<(Vec<usize>, Vec<usize>)>,
}

/// Solves where chamfers of one convexity mitre at a vertex `at` of as many edges (row
/// `BL22`): each chamfer's plane runs on until the others cut it. In its plane, the strip
/// between its rails, long both ways, is clipped by every other chamfer's plane to the side
/// away from the vertex (the side its own chamfer keeps, convex or concave alike); what
/// stays of the strip's far side is the chamfer's end, a chain of ridges, each shared with
/// the chamfer that cut it. The points are merged across chamfers within `reach` (four planes
/// through one point, an octahedron's equal apex), a ridge shorter than that dropped.
///
/// `None` (the corner is not this closed form) where a plane passes through the vertex, a
/// chain does not run from rail 0 to rail 1 on ridges alone, a rail is cut first by a chamfer
/// other than the one sharing its support, an inner point leaves the cone the vertex's
/// edges span (`cone`: each support's normal into it), or a ridge is not met from both of its
/// chamfers.
fn apex_ends(at: Point3, strips: &[Strip], cone: &[Vec3], reach: f64) -> Option<ApexEnds> {
    let scale = strips
        .iter()
        .flat_map(|s| s.rails.iter().map(|(_, p)| (*p - at).length()))
        .fold(reach, f64::max);
    let long = 1e3 * scale;
    // each plane's side away from the vertex: `side(j, p) >= 0`
    let mut signs = Vec::with_capacity(strips.len());
    for s in strips {
        let (q, n) = s.plane;
        let h = n.dot(at - q);
        if !(h.abs() > 1e-9 * scale) {
            return None;
        }
        signs.push(-h.signum());
    }
    let side = |j: usize, p: Point3| -> Option<f64> {
        let s = strips.get(j)?;
        Some(signs.get(j)? * s.plane.1.dot(p - s.plane.0))
    };
    let mut points: Vec<Point3> = Vec::new();
    let mut index = |p: Point3| -> usize {
        if let Some(k) = points.iter().position(|q| (*q - p).length() <= reach) {
            return k;
        }
        points.push(p);
        points.len() - 1
    };
    let mut chains = Vec::with_capacity(strips.len());
    for (i, s) in strips.iter().enumerate() {
        let foot = |o: Point3| o + s.dir * s.dir.dot(at - o);
        let [(f0, o0), (f1, o1)] = s.rails;
        let (r0, r1) = (foot(o0), foot(o1));
        let mut poly = vec![
            (r0 + s.dir * long, Side::Rail(0)),
            (r0 - s.dir * long, Side::Far),
            (r1 - s.dir * long, Side::Rail(1)),
            (r1 + s.dir * long, Side::Back),
        ];
        for j in (0..strips.len()).filter(|&j| j != i) {
            let mut out = Vec::with_capacity(poly.len() + 1);
            for (k, &(a, lab)) in poly.iter().enumerate() {
                let &(b, _) = poly.get((k + 1) % poly.len())?;
                let (sa, sb) = (side(j, a)?, side(j, b)?);
                let cut = || a + (b - a) * (sa / (sa - sb));
                match (sa >= 0.0, sb >= 0.0) {
                    (true, true) => out.push((a, lab)),
                    (true, false) => {
                        out.push((a, lab));
                        out.push((cut(), Side::Ridge(j)));
                    }
                    (false, true) => out.push((cut(), lab)),
                    (false, false) => {}
                }
            }
            poly = out;
        }
        // the chain: from the end of rail 0 to the start of rail 1, on ridges alone
        let m = poly.len();
        let k0 = poly.iter().position(|(_, l)| *l == Side::Rail(0))?;
        let &(p, mut lab) = poly.get((k0 + 1) % m)?;
        let mut chain = vec![index(p)];
        let mut across = Vec::new();
        let mut step = 1;
        loop {
            match lab {
                Side::Rail(1) => break,
                Side::Ridge(_) if step < m => {}
                _ => return None,
            }
            step += 1;
            let &(q, next) = poly.get((k0 + step) % m)?;
            let id = index(q);
            if chain.last() != Some(&id) {
                chain.push(id);
                if let Side::Ridge(j) = lab {
                    across.push(j);
                }
            }
            lab = next;
        }
        if chain.len() < 2 {
            return None;
        }
        // each rail is cut first by the chamfer sharing its support
        let shares = |j: usize, f: FaceId| {
            strips
                .get(j)
                .is_some_and(|t| t.rails.iter().any(|r| r.0 == f))
        };
        if !(across.first().is_some_and(|&j| shares(j, f0))
            && across.last().is_some_and(|&j| shares(j, f1)))
        {
            return None;
        }
        chains.push((chain, across));
    }
    // inner points inside the cone; each ridge met from both its chamfers
    let tol = 1e-9 * scale;
    let mut ridges: Vec<(usize, usize, usize, usize)> = Vec::new();
    for (i, (chain, across)) in chains.iter().enumerate() {
        for &k in chain.iter().skip(1).take(chain.len().saturating_sub(2)) {
            let p = *points.get(k)?;
            if !cone.iter().all(|c| c.dot(p - at) > tol) {
                return None;
            }
        }
        for (w, &j) in chain.windows(2).zip(across) {
            let (&[a, b], lo, hi) = (w, i.min(j), i.max(j)) else {
                return None;
            };
            ridges.push((lo, hi, a.min(b), a.max(b)));
        }
    }
    ridges.sort_unstable();
    let paired = ridges.len().is_multiple_of(2)
        && ridges.chunks(2).all(|c| matches!(c, [x, y] if x == y))
        && ridges.windows(3).all(|w| !matches!(w, [x, _, z] if x == z));
    paired.then_some(ApexEnds { points, chains })
}

/// The cone the edges `edges` at `v` span: each support's normal into it, the one side of
/// the support every other edge leaves on. `None` where an edge does not leave strictly
/// inside a support's side (a cone that is not convex, or a support's edges in line).
fn cone_of(body: &Brep, v: VertexId, edges: &[EdgeId]) -> Option<Vec<Vec3>> {
    Some(
        faced_cone(body, v, edges)?
            .into_iter()
            .map(|(_, c)| c)
            .collect(),
    )
}

/// [`cone_of`], each normal with its support: one per edge and support, in edge order.
fn faced_cone(body: &Brep, v: VertexId, edges: &[EdgeId]) -> Option<Vec<(FaceId, Vec3)>> {
    let mut dirs = Vec::with_capacity(edges.len());
    for &e in edges {
        let (a, faces) = away(body, e, v).ok()?;
        dirs.push((e, a, faces));
    }
    let mut out = Vec::with_capacity(edges.len());
    for &(e, a, faces) in &dirs {
        for f in faces {
            let j = beside(body, f, e, v).ok()?;
            let &(_, b, _) = dirs.iter().find(|d| d.0 == j)?;
            let c = a.cross(b).normalized()?.as_vec();
            let rest: Vec<Vec3> = dirs
                .iter()
                .filter(|d| d.0 != e && d.0 != j)
                .map(|d| d.1)
                .collect();
            let sum = rest.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, d| s + *d);
            let c = if c.dot(sum) < 0.0 { -c } else { c };
            if !rest.iter().all(|d| c.dot(*d) > 1e-9) {
                return None;
            }
            out.push((f, c));
        }
    }
    Some(out)
}

/// The mitre's ends at `corner`, from the body: each chamfer's rails at the wedge
/// ([`rails_at`]) on its supports, its plane through them ([`apex_ends`]).
fn apex_route(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<ApexEnds> {
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body.vertex(v)?.point();
    let mut strips = Vec::with_capacity(blended.len());
    for &e in blended {
        let (a, faces) = away(body, e, v).ok()?;
        let mine = rails_at(body, plan, asks, blended, e, v).ok()?;
        let [first, _] = faces;
        let mut rails = [(first, at); 2];
        for ((slot, face), [d, slope]) in rails.iter_mut().zip(faces).zip(mine.line) {
            if slope != 0.0 {
                return None;
            }
            let w = into_face(body, face, e, v).ok()?;
            *slot = (face, at + w * d);
        }
        let [(_, o0), (_, o1)] = rails;
        let n = a.cross(o1 - o0).normalized()?.as_vec();
        strips.push(Strip {
            dir: a,
            plane: (o0, n),
            rails,
        });
    }
    let res = body.resolution().approx().mm();
    mitre_ends(body, v, at, &strips, blended, res, res)
}

/// Whether plane face `face`'s angle at `v` is reflex (above a half turn): its loop turns
/// right at `v` about the plane's front normal (each loop runs with the face on its left,
/// the outer one counter-clockwise about that normal). `None` where the face is not a
/// plane, its loops pass `v` other than once, an edge there is not a curve, or the loop
/// runs straight on at `v`.
pub(crate) fn reflex_at(body: &Brep, face: FaceId, v: VertexId) -> Option<bool> {
    let f = body.face(face)?;
    let Surface::Plane(p) = f.surface() else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let mut found = None;
    for u in f.uses().filter(|u| u.end().id() == v) {
        if found.is_some() {
            return None;
        }
        let arrive = -crate::runout::leaving(body, u.edge().id(), v)?;
        let leave = crate::runout::leaving(body, u.next().edge().id(), v)?;
        let turn = arrive.cross(leave).dot(n);
        if !(turn.abs() > 1e-9) {
            return None;
        }
        found = Some(turn < 0.0);
    }
    found
}

/// The unit direction into `face` from line edge `e`, square to it at its end `v`: towards
/// the face's other edge at `v` where the face's angle there is below a half turn, away from
/// it where the angle is reflex ([`reflex_at`]; the pin's `chamfer_planes_at`, #23136), the
/// face then lying on the far side of the edge's line from the other edge.
pub(crate) fn into_face(
    body: &Brep,
    face: FaceId,
    e: EdgeId,
    v: VertexId,
) -> Result<Vec3, SetbackError> {
    let (a, _) = away(body, e, v)?;
    let (b, _) = away(body, beside(body, face, e, v)?, v)?;
    let w = (b - a * b.dot(a))
        .normalized()
        .ok_or(SetbackError::FaceCorner { face })?
        .as_vec();
    Ok(if reflex_at(body, face, v) == Some(true) {
        -w
    } else {
        w
    })
}

/// Solves where three chamfers of both convexities mitre at a vertex `at` of three edges
/// (row `BL22b`, the pin's #23136 mitre): one face's angle at the vertex is reflex (`reflex`,
/// the face between the two chamfers of one convexity, the pair; the third is the odd one).
/// The corner is the odd chamfer's wedge added (or taken off) and the pair's taken off (or
/// added), the pair's planes running on over the odd one's wedge until all three meet in
/// one point `M`; the mitre is the three lines from the rails' crossing on each support to
/// `M`, each chamfer's chain its two crossings and `M`. It exists where (the pin's
/// `MitreForms` of both convexities, each strictly by more than `gate`): `M` is on the
/// odd chamfer's side of each of its supports (between its rails), on the pair's side of
/// the reflex face, and each crossing lies on the vertex's side of the third chamfer's
/// plane (the line of the pair is a crease of the other convexity, so the opposite sign to
/// [`apex_ends`]'s). `M` lies past the pair's rails on the odd chamfer's supports: their
/// planes run on there, which is no test. `None` where it does not exist, the planes do
/// not meet in one point, a rail lies in a support it does not touch, or two of the points
/// lie within `reach`.
fn mixed_ends(
    at: Point3,
    strips: &[Strip],
    supports: &[(FaceId, Vec3)],
    reflex: FaceId,
    gate: f64,
    reach: f64,
) -> Option<ApexEnds> {
    let [s0, s1, s2] = strips else {
        return None;
    };
    let rows = [s0.plane.1, s1.plane.1, s2.plane.1];
    let h = |s: &Strip| s.plane.1.dot(s.plane.0 - at);
    let m = at + solve3_rows(rows, Vec3::new(h(s0), h(s1), h(s2)))?;
    let on = |s: &Strip, f: FaceId| s.rails.iter().find(|r| r.0 == f).map(|r| r.1);
    let other = |i: usize, f: FaceId| {
        (0..3).find(|&j| j != i && strips.get(j).is_some_and(|s| on(s, f).is_some()))
    };
    let normal = |f: FaceId| supports.iter().find(|(g, _)| *g == f).map(|(_, n)| *n);
    // `p` strictly on the side of support `f` (through the vertex) that `by` lies on
    let beside_of = |f: FaceId, p: Point3, by: Point3| -> Option<bool> {
        let n = normal(f)?;
        let lean = n.dot(by - at);
        let scale = (by - at).length();
        (lean.abs() > 1e-9 * scale).then(|| n.dot(p - at) * lean.signum() > gate)
    };
    // the pair: the chamfers with a rail on the reflex face; the odd one has none
    let odd = (0..3).find(|&i| strips.get(i).is_some_and(|s| on(s, reflex).is_none()))?;
    let pair: Vec<usize> = (0..3).filter(|&i| i != odd).collect();
    let [(fa, oa), (fb, ob)] = strips.get(odd)?.rails;
    let mut holds = beside_of(fa, m, ob)? && beside_of(fb, m, oa)?;
    for &i in &pair {
        let s = strips.get(i)?;
        let (_, rest) = *s.rails.iter().find(|r| r.0 != reflex)?;
        holds &= beside_of(reflex, m, rest)?;
    }
    // each support's crossing: the rail of one of its chamfers where the other's plane cuts it
    let mut faces: Vec<FaceId> = Vec::with_capacity(3);
    let mut points: Vec<Point3> = Vec::with_capacity(4);
    for (i, s) in strips.iter().enumerate() {
        for (f, o) in s.rails {
            if faces.contains(&f) {
                continue;
            }
            let j = other(i, f)?;
            let t = strips.get(j)?;
            let along = t.plane.1.dot(s.dir);
            if !(along.abs() > 1e-12) {
                return None;
            }
            let x = o + s.dir * (t.plane.1.dot(t.plane.0 - o) / along);
            // the third chamfer's plane: the crossing on the vertex's side of it
            let k = (0..3).find(|&k| k != i && k != j)?;
            let (q, n) = strips.get(k)?.plane;
            let side = n.dot(at - q);
            if !(side.abs() > 0.0) {
                return None;
            }
            holds &= n.dot(x - q) * side.signum() > gate;
            faces.push(f);
            points.push(x);
        }
    }
    if !holds || faces.len() != 3 {
        return None;
    }
    points.push(m);
    for (k, p) in points.iter().enumerate() {
        if points
            .iter()
            .skip(k + 1)
            .any(|q| (*q - *p).length() <= reach)
        {
            return None;
        }
    }
    let mut chains = Vec::with_capacity(3);
    for (i, s) in strips.iter().enumerate() {
        let [(f0, _), (f1, _)] = s.rails;
        let index = |f: FaceId| faces.iter().position(|g| *g == f);
        chains.push((
            vec![index(f0)?, 3, index(f1)?],
            vec![other(i, f0)?, other(i, f1)?],
        ));
    }
    Some(ApexEnds { points, chains })
}

/// The mitre's ends at chamfers `strips` at vertex `v` (at `at`) of the edges `edges`: three
/// of both convexities' ([`mixed_ends`]) where three plane supports meet and exactly one's
/// angle at `v` is reflex, else one convexity's ([`apex_ends`]) where the edges span a
/// convex cone. Three edges span a cone whatever their faces, so the reflex face decides:
/// at a vertex of three edges all of one convexity no face's angle is reflex (the solid
/// near it, or its complement, is three half-spaces' meet), and one with a reflex face and
/// curved or more supports is not solved here.
fn mitre_ends(
    body: &Brep,
    v: VertexId,
    at: Point3,
    strips: &[Strip],
    edges: &[EdgeId],
    gate: f64,
    reach: f64,
) -> Option<ApexEnds> {
    let mut supports: Vec<(FaceId, Vec3)> = Vec::with_capacity(strips.len());
    let mut reflex = Vec::with_capacity(1);
    for s in strips {
        for (f, _) in s.rails {
            if supports.iter().any(|(g, _)| *g == f) {
                continue;
            }
            let normal = match body.face(f)?.surface() {
                Surface::Plane(p) => Vec3::from(p.normal(Point2::new(0.0, 0.0))),
                _ => Vec3::new(0.0, 0.0, 0.0),
            };
            supports.push((f, normal));
            if reflex_at(body, f, v) == Some(true) {
                reflex.push(f);
            }
        }
    }
    match (strips.len(), supports.len(), reflex.as_slice()) {
        (3, 3, &[r]) => mixed_ends(at, strips, &supports, r, gate, reach),
        (3, _, [_, ..]) => None,
        _ => apex_ends(at, strips, &cone_of(body, v, edges)?, reach),
    }
}

/// The planned chain holding `e`.
pub(crate) fn planned_of(plan: &Plan, e: EdgeId) -> Option<&crate::Planned> {
    plan.chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.edge() == e))
}

pub(crate) fn bend_of(plan: &Plan, e: EdgeId) -> Option<Bend> {
    planned_of(plan, e).map(crate::Planned::bend)
}

/// The ask that blends `e`.
pub(crate) fn ask_of<'a>(plan: &Plan, asks: &'a [BlendAsk], e: EdgeId) -> Option<&'a BlendAsk> {
    planned_of(plan, e).and_then(|c| asks.get(c.ask()))
}

/// The ball's radius of the ask that blends `e`; `None` for a size that is not a ball's.
fn size_of(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> Option<Length> {
    ask_of(plan, asks, e).and_then(|a| a.size.radius())
}

/// Whether `e` is blended by a ball's circular round, the only one the closed corners take.
fn ball_round(plan: &Plan, asks: &[BlendAsk], e: EdgeId) -> bool {
    planned_of(plan, e)
        .and_then(|c| asks.get(c.ask()))
        .is_some_and(|a| a.section == Section::Circle && a.size.radius().is_some())
}

/// Whether every round at the corner has one size (to a part in 10^12).
fn equal_sizes(plan: &Plan, asks: &[BlendAsk], blended: &[EdgeId]) -> bool {
    let sizes: Option<Vec<f64>> = blended
        .iter()
        .map(|&e| size_of(plan, asks, e).map(Length::mm))
        .collect();
    sizes.is_some_and(|s| {
        s.windows(2)
            .all(|w| matches!(w, [a, b] if (a - b).abs() <= 1e-12 * a.abs().max(b.abs())))
    })
}

/// A suitcase corner at `corner` (row `BL13`): three convex plane rounds on line edges, two
/// of one radius `r` and the third, the returned edge, of radius `R >= 2 r` square to both.
/// The torus the small ball sweeps about the large round's axis meets all three: its outer
/// equator is the large round's section, its meridians the small rounds' sections, and its
/// top circle lies on the small rounds' shared face. `R = 2 r` is the horn torus.
///
/// # Errors
///
/// [`SetbackWhy::SpindleTorus`] where `r < R < 2 r`; [`SetbackWhy::UnequalSizes`] for any
/// other unequal corner (no pair of equal radii, the odd one smaller, a round not a plane
/// round along a line, an edge not square to the others, or concave rounds).
fn suitcase(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<EdgeId, SetbackWhy> {
    let no = SetbackWhy::UnequalSizes;
    let v = corner.vertex();
    let [a, b, c] = *corner.blended() else {
        return Err(no);
    };
    if corner.kind()
        != (CornerKind::Meet {
            bend: Some(Bend::Convex),
        })
    {
        return Err(no);
    }
    let size = |e| size_of(plan, asks, e).map(Length::mm).ok_or(no);
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    let (sa, sb, sc) = (size(a)?, size(b)?, size(c)?);
    let (big, small, big_r, r) = if same(sa, sb) {
        (c, [a, b], sc, sa)
    } else if same(sa, sc) {
        (b, [a, c], sb, sa)
    } else if same(sb, sc) {
        (a, [b, c], sa, sb)
    } else {
        return Err(no);
    };
    if !(big_r > r) || ![a, b, c].iter().all(|&e| plane_round(body, e)) {
        return Err(no);
    }
    let dir = |e| away(body, e, v).map(|(d, _)| d).map_err(|_| no);
    let ub = dir(big)?;
    for e in small {
        if !(dir(e)?.dot(ub).abs() <= SQUARE) {
            return Err(no);
        }
    }
    if !(big_r >= 2.0 * r) && !same(big_r, 2.0 * r) {
        return Err(SetbackWhy::SpindleTorus);
    }
    Ok(big)
}

/// The shrunk solid's corner at `corner`, a vertex of four or more equal plane rounds of one
/// convexity on line edges and no other edge ([`shrunk_apex`]); `None` where the cone is not
/// convex ([`cone_of`]).
fn apex_of(body: &Brep, plan: &Plan, asks: &[BlendAsk], corner: &Corner) -> Option<Apex> {
    let blended = corner.blended();
    let r = size_of(plan, asks, *blended.first()?)?.mm();
    let at = body.vertex(corner.vertex())?.point();
    let floor = RIDGE * body.resolution().approx().mm();
    shrunk_apex(body, corner.vertex(), at, blended, r, floor)
}

/// What the solid shrunk by `r` has where the supports of `edges` meet at `v` (at `at`), a
/// vertex of four or more equal plane rounds (rows `BL29b`, `BL29c`). Rounding every edge is
/// the shrunk solid grown back by `r` (research 80 "`BL29b` as built"), so its corner is a
/// sphere patch about each vertex of the shrunk solid there and a round about each edge:
///
/// - [`Apex::One`]: one point `x` at `r` into the cone from every support, `c · (x - at) =
///   r` for each support's normal `c` into the cone ([`cone_of`]), solved by least squares
///   and kept where every support's residual is within [`ONE_BALL`] of `r`: one ball;
/// - [`Apex::Ridge`]: four supports whose planes `r` inside meet on one edge longer than
///   `floor`, two balls and a round along that edge ([`ridge`]);
/// - [`Apex::Split`]: anything else (more supports whose planes meet on more than one
///   edge, or a ridge shorter than `floor`).
///
/// `None` where the cone is not convex.
fn shrunk_apex(
    body: &Brep,
    v: VertexId,
    at: Point3,
    edges: &[EdgeId],
    r: f64,
    floor: f64,
) -> Option<Apex> {
    let supports = faced_cone(body, v, edges)?;
    // (sum c c^T) y = r sum c, y = x - v; the matrix is symmetric, so its columns are rows
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for (_, c) in &supports {
        c0 += *c * c.x;
        c1 += *c * c.y;
        c2 += *c * c.z;
        rhs += *c * r;
    }
    if let Some(y) = solve3([c0, c1, c2], rhs)
        && supports
            .iter()
            .all(|(_, c)| (c.dot(y) - r).abs() <= ONE_BALL * r)
    {
        return Some(Apex::One);
    }
    let mut faces: Vec<(FaceId, Vec3)> = Vec::with_capacity(4);
    for &(f, c) in &supports {
        if !faces.iter().any(|(g, _)| *g == f) {
            faces.push((f, c));
        }
    }
    Some(ridge(at, &faces, r, floor).map_or(Apex::Split, Apex::Ridge))
}

/// The ridge the planes `r` inside four supports (each its face and normal into the cone
/// at `at`) meet on, where they meet on one edge longer than `floor` (row `BL29c`): the two
/// supports `pair` whose inner planes cross on a line inside the other two, and on it the
/// two points `centres` where each other support's inner plane cuts it, `third` the
/// support each centre also touches. Every other inner plane must stand beyond `r`
/// (by more than [`ONE_BALL`]) from each centre, so exactly one pair qualifies; `None`
/// where none does (or both), or the edge is shorter than `floor`.
fn ridge(at: Point3, faces: &[(FaceId, Vec3)], r: f64, floor: f64) -> Option<Ridge> {
    let [s0, s1, s2, s3] = *faces else {
        return None;
    };
    let mut found = None;
    for (p, q, s, t) in [(s0, s1, s2, s3), (s0, s2, s1, s3), (s0, s3, s1, s2)] {
        for (p, q, s, t) in [(p, q, s, t), (s, t, p, q)] {
            let corner = |third: Vec3| solve3_rows([p.1, q.1, third], Vec3::new(r, r, r));
            let (Some(a), Some(b)) = (corner(s.1), corner(t.1)) else {
                continue;
            };
            let beyond = |c: Vec3, y: Vec3| c.dot(y) > r * (1.0 + ONE_BALL);
            if beyond(t.1, a) && beyond(s.1, b) {
                if found.is_some() {
                    return None;
                }
                found = Some(Ridge {
                    pair: [p.0, q.0],
                    third: [s.0, t.0],
                    centres: [at + a, at + b],
                });
            }
        }
    }
    let ridge = found?;
    let [a, b] = ridge.centres;
    ((a - b).length() > floor).then_some(ridge)
}

/// The solution of `m y = rhs`, `m` given by its columns (or, symmetric, its rows), by
/// Cramer's rule; `None` where `m` is singular.
fn solve3([c0, c1, c2]: [Vec3; 3], rhs: Vec3) -> Option<Vec3> {
    let d = c0.dot(c1.cross(c2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    Some(Vec3::new(
        rhs.dot(c1.cross(c2)) / d,
        c0.dot(rhs.cross(c2)) / d,
        c0.dot(c1.cross(rhs)) / d,
    ))
}

/// The solution of `n_i · y = rhs_i` for the rows `n`; `None` where they are dependent.
fn solve3_rows([n0, n1, n2]: [Vec3; 3], rhs: Vec3) -> Option<Vec3> {
    let d = n0.dot(n1.cross(n2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    Some((n1.cross(n2) * rhs.x + n2.cross(n0) * rhs.y + n0.cross(n1) * rhs.z) / d)
}

/// The shrunk solid's corner at a vertex of four or more equal plane rounds ([`shrunk_apex`]).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Apex {
    /// One point: one ball touches every support (row `BL29b`).
    One,
    /// One edge: two balls and a round along it (row `BL29c`).
    Ridge(Ridge),
    /// More than one edge, or an edge too short to build: refused (row `BL29c`).
    Split,
}

/// The shrunk solid's one edge at a four-support vertex ([`ridge`]): the supports it lies
/// `r` inside of, the support each end's ball also touches, and its ends (the balls'
/// centres).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Ridge {
    pair: [FaceId; 2],
    third: [FaceId; 2],
    centres: [Point3; 2],
}

/// The shortest ridge built, as a multiple of the resolution's approximation: a shorter one
/// leaves its round a sliver between vertices the insertion may not tell apart.
const RIDGE: f64 = 100.0;

/// How far, as a part of the radius, a support may stand from the one ball of a corner of
/// four or more rounds ([`shrunk_apex`]): rounding, far under any resolution.
const ONE_BALL: f64 = 1e-9;

/// The cosine below which a suitcase's small edges are square to its large one.
const SQUARE: f64 = 1e-9;

/// One side of a cap at a smooth vertex ([`cap_spokes`]): the support `face`, the rail's
/// foot on it at the vertex, its edge `next` at the vertex besides the round's, and how
/// the spoke lies along that edge ([`SpokeKind`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Spoke {
    pub(crate) face: FaceId,
    pub(crate) foot: Point3,
    /// The spine parameter of the foot.
    pub(crate) t: f64,
    pub(crate) next: EdgeId,
    pub(crate) kind: SpokeKind,
}

impl Spoke {
    /// Whether the spoke runs along its next edge (split there, or the whole of it).
    pub(crate) fn along(&self) -> bool {
        matches!(self.kind, SpokeKind::Split | SpokeKind::Whole)
    }
}

/// How a cap's spoke lies against its support's next edge at the vertex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum SpokeKind {
    /// The edge leans away from the round: the spoke is a new line on the support from the
    /// foot to the vertex (on a cylinder along the round, its arc in the cap's plane).
    Lean,
    /// The edge is a line from the vertex through the foot and on past it: it is split at
    /// the foot, and its piece to the vertex is the spoke, between the cap and its other
    /// face.
    Split,
    /// The edge is a line from the vertex whose far vertex is the foot (row `BL38c`): the
    /// whole edge is the spoke, between the cap and its other face, and the rail ends on
    /// that vertex. Read only beside a loop's neighbour ([`Next::InLoop`]).
    Whole,
    /// The edge is a line from the vertex toward the foot that ends short of it, `room`
    /// long (row `BL38c`): the size is too large for the support. Read only beside a
    /// loop's neighbour ([`Next::InLoop`]); no cap is built on it.
    Short {
        /// The edge's length, in mm.
        room: f64,
    },
}

/// The least cosine between the edge's direction out through a smooth vertex and a next
/// edge that leans away from the round there (a next edge square to it lies in the cap
/// plane, and is a spoke or crosses the round).
const LEAN: f64 = 1e-9;

/// The largest cosine between a plane cliff's apex line and its shared support's normal
/// (the line lies in the support).
const APEX: f64 = 1e-9;

/// The cap where the round of `e` ends at the smooth vertex `v` (row `BL10`), read off the
/// body before anything is written.
#[derive(Debug, Clone)]
pub(crate) struct Cap {
    pub(crate) vertex: VertexId,
    /// The round's edge.
    pub(crate) edge: EdgeId,
    pub(crate) point: Point3,
    /// The spokes, in the run's support order.
    pub(crate) spokes: [Spoke; 2],
    /// The plane through the vertex square to the edge, one holding a support's crease there
    /// ([`smooth_cap`]), or that of the end face `on`, its normal out of the solid.
    pub(crate) plane: Surface,
    /// The plane end face the cap is on (row `PF922`); `None` for the plane square to the
    /// edge.
    pub(crate) on: Option<FaceId>,
    /// The face the cap is built into ([`crate::FaceEnd::Capped`]'s `wall`, row
    /// `PF934`): set only by [`crate::free_cap::two_caps`], on each of two rounds that end
    /// apart whose cap has a flush wall (rows `PF993`, `PF1018`). `None` for every other cap.
    pub(crate) wall: Option<FaceId>,
    /// Its sides: support 0's, turned where support 0's front is the solid's.
    pub(crate) sides: [ShellId; 2],
}

/// The cap where the round of `e` ends at the smooth vertex `v` (row `BL10`), its spokes in
/// the run's support order; `None` where no plane cap closes it: a support with
/// no one edge at `v` besides `e` (collapsed edges, a sphere's poles, not counted), or one whose edge leans over the round (the cap would cut
/// it: a held cap, research 80 `BL10` Open), or runs through the foot but is no line or ends
/// short of it.
pub(crate) fn cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    cap_by(body, plan, v, e, Next::One, CapOn::Square)
}

/// The cap of an End at the smooth vertex `v` (row `BL10`, the pin's `make_end_at_smooth_vertex`):
/// [`cap`], on the plane that holds a support's crease leaning over the round where one ends
/// there ([`held`], the pin's `end_cap`).
pub(crate) fn smooth_cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    cap_by(body, plan, v, e, Next::One, CapOn::Held)
}

/// The plane a cap lies on ([`cap_by`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum CapOn {
    /// Square to the edge.
    Square,
    /// Square to the edge, or holding a support's crease at the vertex ([`held`]): a smooth
    /// End's.
    Held,
    /// An end face's plane (row `PF922`).
    End(EndPlane),
}

/// The largest sine between a cap's normal and a flush face's ([`runout_cap`]), or the axis
/// of a cylinder it cuts square: a
/// comparison to rounding of directions read from exact data, not a tolerance.
pub(crate) const FLUSH: f64 = 1e-9;

/// The cap of a run-out end at `v` that no end face of two other edges cuts
/// ([`crate::runout::plain_end_face`]):
/// [`cap`]'s plane through the vertex, square to `e`, where a planar face at `v` other than
/// the round's supports lies in that plane, so the round ends flush with it (row PT6, pin
/// `blend_corner::end`'s End at a vertex its round runs out at, built at the vertex: a round
/// past the vertex would leave the material through that face). `None` where an end face
/// cuts it, no cap closes it, or no face is flush with the cap: the round runs on past the
/// vertex there until it leaves the material, which no cap builds.
pub(crate) fn runout_cap(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> Option<Cap> {
    if crate::runout::plain_end_face(body, plan, v, e).is_some() {
        return None;
    }
    let c = cap(body, plan, v, e)?;
    let Surface::Plane(p) = &c.plane else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let supports: Vec<FaceId> = c.spokes.iter().map(|s| s.face).collect();
    let flush = body.vertex(v)?.edges().any(|x| {
        x.fins()
            .any(|f| !supports.contains(&f.face) && flush_with(body, f.face, n))
    });
    flush.then_some(c)
}

/// Whether `face` is a plane square to the unit direction `n`.
pub(crate) fn flush_with(body: &Brep, face: FaceId, n: Vec3) -> bool {
    body.face(face).is_some_and(|f| match f.surface() {
        Surface::Plane(q) => {
            n.cross(Vec3::from(q.normal(Point2::new(0.0, 0.0))))
                .length()
                <= FLUSH
        }
        _ => false,
    })
}

/// The end face whose plane `cap`, the free cap of the round of `e` at `v`, lies on, where
/// the round ends there though the cut of both end faces would close it too (row `PF923`):
/// the end face the pin puts its own cap on, which the cap is built into (row `PF934`).
/// `None` where the round does not end so.
///
/// The pin (`make_nx1_corner_topology`, `finish_nx1_end`) asks of each support's edge at the
/// vertex whether it bends as the round's edge does, a smooth one counting as if it did
/// (WR-600). Where one does and the other does not (a cliff), the round is closed on the
/// extended surface of the end face at the cliff's edge, whatever lies at the smooth one: a
/// flat top that runs on into a round past the end of the edge is not cut. With two cliffs
/// the pin closes the round on one of the two end faces, which one by the order of the
/// vertex's edges; here that end is the cut of both faces, or the plane of the squarer one
/// where neither side edge leaves the vertex in the other's end face
/// ([`crate::free_cap::end_plane`], row `PF922`).
pub(crate) fn cliff_face(body: &Brep, plan: &Plan, cap: &Cap) -> Option<FaceId> {
    let corner = plan.corner(cap.vertex)?;
    let supports = cap.spokes.map(|s| s.face);
    let (_, ends) = two_end_faces(body, corner.others(), supports)?;
    // the plan's reading of each side ([`crate::Corner::same_side`])
    let [Some(a), Some(b)] = supports.map(|s| corner.same_side(s)) else {
        return None;
    };
    let Surface::Plane(p) = &cap.plane else {
        return None;
    };
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    let [f, g] = ends;
    match [a, b] {
        [true, false] => Some(g).filter(|&g| flush_with(body, g, n)),
        [false, true] => Some(f).filter(|&f| flush_with(body, f, n)),
        _ => None,
    }
}

/// How a cap's spoke finds its support's next edge at the vertex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Next {
    /// The support's one edge at the vertex besides the round's (row `BL10`).
    One,
    /// The edge beside the round's in the support's loop at the vertex: the edge that
    /// bounds the same sector of the support there, where the support passes through the
    /// vertex more than once (row `BL38b`).
    InLoop,
}

/// The edge beside `e` in `face`'s loop at `v`; `None` where `e` is used other than once in
/// the face or its use does not end at `v` on one side only.
fn in_loop(body: &Brep, face: FaceId, v: VertexId, e: EdgeId) -> Option<EdgeId> {
    let f = body.face(face)?;
    let mut found = f
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter(|u| u.record().edge == e);
    let u = found.next()?;
    if found.next().is_some() {
        return None;
    }
    let at_end = u.end().id() == v;
    let at_start = u.start().id() == v;
    let beside = match (at_start, at_end) {
        (false, true) => u.next(),
        (true, false) => u.prev(),
        _ => return None,
    };
    let id = beside.record().edge;
    (id != e).then_some(id)
}

/// A plane end face the cap of a round is put on, in place of the plane square to its edge
/// (row `PF922`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct EndPlane {
    pub(crate) face: FaceId,
    /// Its unit normal, on the side the edge runs out through the vertex.
    pub(crate) out: Vec3,
}

/// The normal, along `out` (the edge `e`'s direction out through its end `v`), of the plane
/// a smooth vertex's cap lies on where a support ends at `v` in a crease that leans over the
/// round (the pin's `end_smooth::end_cap`, tangency-labs/solidcraft#15437): the round ends where
/// its first rail reaches the end of its face. An edge at `v` on a support, other than `e`, is
/// such an end where its faces meet at more than the tolerance over the round's radius (the
/// pin's `is_crease_at`; a tangent end is rolled over), it leaves `v` off `e`'s line by more
/// than the pin's tangency, and leans over the round by more than the tolerance at the rail's
/// distance from `e`; the cap holds the point where the rail meets it. One such end: the plane
/// through it otherwise square to `e`; two: the plane through both. `None` where none, the cap
/// square to `e`.
fn held(body: &Brep, run: &Run, e: EdgeId, v: VertexId, out: Vec3, tol: f64) -> Option<Vec3> {
    let point = body.vertex(v)?.point();
    let edge = body.edge(e)?;
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return None;
    };
    let t = if edge.start().id() == v {
        interval.min()
    } else {
        interval.max()
    };
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let [s0, s1] = run.blend().supports();
    let feet = [s0, s1].map(|s| s.surface().point(s.rail().point(t)));
    // the round's radius at the vertex, and the angle past which a face's end is a crease;
    // the pin's tangency where the section has none
    let crease_sin = match run
        .blend()
        .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
    {
        Ok(st) if st.radius() > 0.0 => fmath::sin((tol / st.radius()).min(FRAC_PI_2)),
        _ => PIN_TANGENCY_SIN,
    };
    let cos = (1.0 - PIN_TANGENCY_SIN * PIN_TANGENCY_SIN).sqrt();
    let onto = -out;
    let mut held: Vec<Vec3> = Vec::new();
    for (k, &face) in run.faces().iter().enumerate() {
        // the rail's distance from the edge at the vertex
        let reach = (*feet.get(k)? - point).length();
        for x in body.vertex(v)?.edges() {
            if x.id() == e || !x.fins().any(|f| f.face == face) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = x.shape() else {
                continue;
            };
            let at = if x.start().id() == v {
                interval.min()
            } else {
                interval.max()
            };
            let crease = match crate::chain::read(body, x.id(), at, budget, stop) {
                Ok(r) => {
                    let [n0, n1] = r.n;
                    n0.cross(n1).length() > crease_sin * n0.length() * n1.length()
                }
                Err(_) => false,
            };
            if !crease {
                continue;
            }
            let Some(d) = crate::runout::leaving(body, x.id(), v) else {
                continue;
            };
            let lean = d.dot(onto);
            // tangent to the edge's line: the edge the round runs on into, or a face's end
            // closing to a cusp, which no rail reaches
            if lean.abs() >= cos {
                continue;
            }
            // the square plane's trace stays on the face, or the plane holding the end meets
            // it at the rail's distance within the tolerance of the square one
            let side = (1.0 - lean * lean).sqrt();
            if lean <= 0.0 || reach * lean <= tol * side {
                continue;
            }
            // where the rail meets the face's end: the end at the rail's distance from the edge
            let near = point + d * (reach / side);
            let met = curve.invert(near, Some(interval)).ok()?.foot().point;
            let dir = (met - point).normalized().map_or(d, |u| *u);
            if !held.iter().any(|h| h.cross(dir).length() <= 1e-12) {
                held.push(dir);
            }
        }
    }
    let tangent = out;
    let through = match held.as_slice() {
        [] => return None,
        [d] => tangent - *d * tangent.dot(*d),
        [d0, d1, ..] => {
            let both = d0.cross(*d1);
            if both.length() <= 1e-12 {
                tangent - *d0 * tangent.dot(*d0)
            } else {
                both
            }
        }
    };
    let n = *through.normalized()?;
    Some(if n.dot(out) < 0.0 { -n } else { n })
}

/// The spine parameter where `rail` crosses the plane through `at` with normal `m`, from the
/// vertex's `t0`, the spine straight and run at `d` ([`straight_rate`]): the parameter moved by the point's distance
/// from the plane along the spine until it comes no nearer (one move for a rail parallel to
/// the spine). `None` where it does not come within `tol` of the plane.
fn station_on(
    rail: impl Fn(f64) -> Point3,
    (at, m): (Point3, Vec3),
    t0: f64,
    d: Vec3,
    tol: f64,
) -> Option<f64> {
    let rate = d.dot(m);
    let off = |t: f64| (rail(t) - at).dot(m);
    let (mut t, mut left) = (t0, off(t0));
    for _ in 0..STATION_STEPS {
        let next = t - left / rate;
        let now = off(next);
        if !(now.abs() < left.abs()) {
            break;
        }
        (t, left) = (next, now);
    }
    (left.abs() <= tol).then_some(t)
}

/// How far a straight edge runs per unit of its parameter: a line's direction, or the chord
/// of a NURBS curve proved within `tol` of a line ([`crate::flat::line_of`]) over the length
/// of its interval. `None` for any other curve.
pub(crate) fn straight_rate(curve: &Curve, interval: Extent1d, tol: f64) -> Option<Vec3> {
    if let Curve::Line(l) = curve {
        return Some(l.direction());
    }
    crate::flat::line_of(curve, interval, tol)?;
    let chord = curve.point(interval.max()) - curve.point(interval.min());
    Some(chord * (1.0 / interval.length()))
}

/// The most moves [`station_on`] makes.
const STATION_STEPS: usize = 32;

/// [`cap`], the spokes' next edges found as `next` says, on the plane square to the edge, or
/// on the plane of the end face `on`: each foot is then where its rail crosses that plane,
/// and a spoke leans away by the plane's normal. On the square plane a foot the plane holds
/// at the vertex's parameter stays there; one off it (row `PF973`) is the crossing too.
pub(crate) fn cap_by(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    e: EdgeId,
    next: Next,
    on: CapOn,
) -> Option<Cap> {
    let tol = body.resolution().approx().mm();
    let next_rule = next;
    // a piece rolled on over a seam to this end (row PF1002) is capped, not the run, and the
    // seam it crossed bounds the round, not the cap
    let (run, seam) = planned_of(plan, e)?.run_ending(e, v)?;
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let at_start = edge.start().id() == v;
    let (t, side, sign) = if at_start {
        (interval.min(), Approach::Above, -1.0)
    } else {
        (interval.max(), Approach::Below, 1.0)
    };
    // the edge's direction out through the vertex
    let out = Vec3::from(curve.tangent_dir(t, side)?) * sign;
    let point = body.vertex(v)?.point();
    let along = match &on {
        CapOn::Square => None,
        // a crease of a support at the vertex that leans over the round is held by the cap
        // (the pin's `end_cap`), the rails crossing that plane as on a slanted one (PF973)
        CapOn::Held => held(body, run, e, v, out, tol).map(|m| (m, curve.jet::<1>(t, side).d[0])),
        CapOn::End(p) => Some((p.out, straight_rate(curve, *interval, tol)?)),
    };
    // a collapsed edge at the vertex (a sphere's pole, row PF974) has no direction the cap
    // could cut: no spoke runs along it, and it is passed over as the pin's cap edges, the
    // side faces cut by the cap's plane (`calc_end_cap_edges`), pass over every edge there
    let others: Vec<EdgeId> = body
        .vertex(v)?
        .edges()
        .filter(|x| !matches!(x.shape(), EdgeShape::Collapsed))
        .map(scx_brep::Edge::id)
        .filter(|&x| x != e && Some(x) != seam)
        .collect();
    let mut spokes = Vec::with_capacity(2);
    for (s, face) in run.blend().supports().iter().zip(run.faces()) {
        let rail = |t: f64| s.surface().point(s.rail().point(t));
        let t = match along {
            // on the plane square to the edge, where the round's section at the vertex leans
            // off it (a cylinder that runs on at a slant, row PF973), the rail's crossing of
            // it, the spine run at its rate there; a foot the plane holds stays at the vertex
            None if (rail(t) - point).dot(out).abs() <= tol => t,
            None => station_on(rail, (point, out), t, curve.jet::<1>(t, side).d[0], tol)?,
            Some((m, d)) => station_on(rail, (point, m), t, d, tol)?,
        };
        let foot = rail(t);
        let w = foot - point;
        let d = w.length();
        let on: Vec<EdgeId> = match next {
            Next::One => others
                .iter()
                .copied()
                .filter(|&x| {
                    body.edge(x)
                        .is_some_and(|g| g.fins().any(|f| f.face == face))
                })
                .collect(),
            Next::InLoop => in_loop(body, face, v, e).into_iter().collect(),
        };
        let [next] = on.as_slice() else {
            return None;
        };
        let g = body.edge(*next)?;
        let EdgeShape::Curve {
            curve: nc,
            interval: ni,
        } = g.shape()
        else {
            return None;
        };
        let (nt, nside, nsign) = if g.start().id() == v {
            (ni.min(), Approach::Above, 1.0)
        } else {
            (ni.max(), Approach::Below, -1.0)
        };
        let tau = Vec3::from(nc.tangent_dir(nt, nside)?) * nsign;
        let lean = tau.dot(along.map_or(out, |(m, _)| m));
        // along the spoke: the edge's line holds the foot, and reaches past it (split), ends
        // on it (whole) or short of it (row BL38c: the last two beside a loop's neighbour
        // only, so BL10's and BL14i's caps keep their one rule)
        let line = matches!(nc, Curve::Line(_))
            || (along.is_some() && crate::flat::line_of(nc, *ni, tol).is_some());
        let on_line = line && tau.dot(w) > 0.0 && (tau.cross(w)).length() <= tol;
        let len = (g.start().point() - g.end().point()).length();
        let kind = if on_line && len > d + tol {
            SpokeKind::Split
        } else if on_line && next_rule == Next::InLoop && len >= d - tol {
            SpokeKind::Whole
        } else if on_line && next_rule == Next::InLoop {
            SpokeKind::Short { room: len }
        } else if lean > LEAN {
            SpokeKind::Lean
        } else {
            return None;
        };
        spokes.push(Spoke {
            face,
            foot,
            t,
            next: *next,
            kind,
        });
    }
    let spokes: [Spoke; 2] = spokes.try_into().ok()?;
    // the solid lies beyond the cap where the round cuts material away (convex), before it
    // where the round fills (concave)
    let out = along.map_or(out, |(m, _)| m);
    let normal = match bend_of(plan, e) {
        Some(Bend::Concave) => out,
        _ => -out,
    };
    let frame = Frame::new(point, normal, spokes[0].foot - point)?;
    let f0 = body.face(spokes[0].face)?;
    let [front, back] = f0.record().sides;
    let sides = if f0.shell(FaceSide::Front).region().is_solid() {
        [back, front]
    } else {
        [front, back]
    };
    Some(Cap {
        vertex: v,
        edge: e,
        point,
        spokes,
        plane: Surface::Plane(Plane::new(frame)),
        on: match on {
            CapOn::End(p) => Some(p.face),
            CapOn::Square | CapOn::Held => None,
        },
        wall: None,
        sides,
    })
}

/// The curve of a cap's spoke from its rail's end `at` to the vertex `point`, and its
/// interval: a line, or on a cylinder that the cap's `plane` cuts, the arc it cuts square to
/// the axis, the ellipse it cuts at a slant (row `PF973`), and a line along a ruling where it
/// holds the axis's direction; on a sphere, the arc of the circle it cuts (row `PF974`).
/// Where the plane cuts another curved `support` the line is off it, which [`spokes_hold`]
/// refuses.
pub(crate) fn spoke_curve(
    plane: &Surface,
    point: Point3,
    kind: SpokeKind,
    support: &Surface,
    at: Point3,
) -> Option<(Curve, Extent1d)> {
    if let (SpokeKind::Lean, Surface::Cylinder(c), Surface::Plane(p)) = (kind, support, plane) {
        let axis = Vec3::from(c.frame().z());
        let n = Vec3::from(p.frame().z());
        let o = c.frame().origin();
        if axis.cross(n).length() <= FLUSH {
            let centre = o + axis * (point - o).dot(axis);
            return arc(centre, axis, c.radius().mm(), at, point).ok();
        }
        // a plane across the axis at a slant cuts the cylinder in an ellipse (row PF973),
        // centred where the plane meets the axis
        let across = axis.dot(n);
        if across.abs() > FLUSH {
            let centre = o + axis * ((point - o).dot(n) / across);
            // the ellipse turned so that its short arc runs from the rail's end to the vertex
            for n in [n, -n] {
                let cut = plane_cut(centre, n, axis, c.radius().mm()).ok()?;
                let over = cut.arc(at, point).ok()?;
                let start = cut.curve.point(over.min());
                if start.distance(at) < start.distance(point) {
                    return Some((Curve::Ellipse(cut.curve), over));
                }
            }
            return None;
        }
    }
    // a plane cuts a sphere in a circle about the plane's normal, centred at the sphere's
    // centre's foot on the plane (row PF974; the pin's `calc_end_cap_edges` cuts every side
    // face by the cap's plane, here in closed form): the short arc from the rail's end
    if let (SpokeKind::Lean, Surface::Sphere(s), Surface::Plane(p)) = (kind, support, plane) {
        let n = Vec3::from(p.frame().z());
        let o = s.frame().origin();
        let d = (point - o).dot(n);
        let r = s.radius().mm();
        let rho = (r * r - d * d).max(0.0).sqrt();
        return arc(o + n * d, n, rho, at, point).ok();
    }
    let line = Line::through(at, point).ok()?;
    Some((Curve::Line(line), Extent1d::new(0.0, 1.0)?))
}

/// The most points [`spoke_holds`] evaluates to prove one spoke on its support: a line or an
/// arc on a plane or a cylinder takes a few.
const SPOKE_WORK: u64 = 4096;

/// Whether each new edge of `cap` is proved on its support ([`spoke_holds`]). A spoke that is
/// a piece of the support's own edge ([`SpokeKind::Split`]) is on it already.
fn spokes_hold(body: &Brep, cap: &Cap) -> bool {
    let res = body.resolution();
    cap.spokes.iter().all(|s| {
        s.along()
            || body.face(s.face).is_some_and(|f| {
                spoke_holds(&cap.plane, cap.point, s.kind, f.surface(), s.foot, res)
            })
    })
}

/// Whether the spoke from `foot` to `point` ([`spoke_curve`]) is proved on `support` as the
/// edge it becomes: its ends within the approximation tolerance of both, its gap to it
/// certified within the same all along, rounding counted, and its pcurve there of a closed
/// form ([`pcurve_of`]) that lifts onto it within the same. A line on a plane, a ruling, or
/// the arc or ellipse where the plane cuts a cylinder (row `PF973`); a line's miss from its
/// plane's or ruling's pcurve is affine along it, so the lifting check's samples at its ends
/// bound it.
fn spoke_holds(
    plane: &Surface,
    point: Point3,
    kind: SpokeKind,
    support: &Surface,
    foot: Point3,
    res: Resolution,
) -> bool {
    let near = res.approx().mm();
    spoke_curve(plane, point, kind, support, foot).is_some_and(|(curve, over)| {
        curve.point(over.min()).distance(foot) <= near
            && curve.point(over.max()).distance(point) <= near
            && curve_surface_gap(
                &curve,
                &over,
                support,
                Aim::Against(near),
                &mut Budget::new(SPOKE_WORK),
                &Stop::new(),
            )
            .is_ok_and(|g| g.upper() <= near)
            && pcurve_of(&curve, support, over, res).is_ok()
    })
}

/// Whether each rail of `e`'s run that leaves its face at the end away from `v`, where the
/// chain runs on into its next link, has its crossing there read. Beside the tangent edge a cap
/// is cut on, a rail has no crossing, and the plan then reads none of the run's crossings of
/// smooth edges: one at the join is missing too, and with it the section the links meet on.
fn join_read(body: &Brep, plan: &Plan, v: VertexId, e: EdgeId) -> bool {
    let Some((edge, chain)) = body.edge(e).zip(planned_of(plan, e)) else {
        return false;
    };
    let (end, at) = if edge.start().id() == v {
        (1, edge.end().id())
    } else {
        (0, edge.start().id())
    };
    if !matches!(plan.corner(at).map(Corner::kind), Some(CornerKind::Join(_))) {
        return true;
    }
    let runs = chain.trace().map_or(&[][..], crate::Trace::runs);
    runs.iter()
        .zip(chain.leaves())
        .filter(|(run, _)| run.edge() == e)
        .all(|(run, read)| {
            run.ends().iter().enumerate().all(|(j, rail)| {
                !matches!(rail.get(end), Some(TraceEnd::Boundary { .. }))
                    || read.iter().any(|l| l.rail() == j && l.end() == end)
            })
        })
}

/// The faces on `e`, sorted, each once.
fn faces_on(body: &Brep, e: EdgeId) -> Option<Vec<FaceId>> {
    let mut f: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    f.sort_unstable();
    f.dedup();
    Some(f)
}

/// Whether a cliff join is the plane cliff this row builds (row `BL12`): two concave rounds
/// sharing one support `S`, each other support `L_i` pinched at the vertex by one plane cliff
/// face `W_i` (the corner's edge between `L_i` and `W_i`), the two cliffs meeting on the
/// corner's third edge, a line in `S`'s plane. Each round runs on onto its cliff and is cut
/// by it; the cuts meet on `S`'s rail where the line, run on, crosses it. The rounds' own
/// conditions (equal ball radii, planes along lines) are checked by [`classify`].
fn plane_cliff(body: &Brep, plan: &Plan, corner: &Corner) -> bool {
    let ([a, b], others @ [_, _, _]) = (corner.blended(), corner.others()) else {
        return false;
    };
    if a == b
        || [a, b]
            .iter()
            .any(|&&e| bend_of(plan, e) != Some(Bend::Concave))
    {
        return false;
    }
    let (Some(fa), Some(fb)) = (faces_on(body, *a), faces_on(body, *b)) else {
        return false;
    };
    let ([a0, a1], [b0, b1]) = (fa.as_slice(), fb.as_slice()) else {
        return false;
    };
    let shared: Vec<FaceId> = fa.iter().filter(|f| fb.contains(f)).copied().collect();
    let [s] = shared[..] else {
        return false;
    };
    let la = if *a0 == s { *a1 } else { *a0 };
    let lb = if *b0 == s { *b1 } else { *b0 };
    // the one other edge on `l`, and the cliff face across it
    let rim = |l: FaceId| -> Option<(EdgeId, FaceId)> {
        let mut hit = None;
        for &o in others {
            let f = faces_on(body, o)?;
            if let [f0, f1] = f[..]
                && (f0 == l || f1 == l)
            {
                if hit.is_some() {
                    return None;
                }
                hit = Some((o, if f0 == l { f1 } else { f0 }));
            }
        }
        hit
    };
    let (Some((ea, wa)), Some((eb, wb))) = (rim(la), rim(lb)) else {
        return false;
    };
    if ea == eb || wa == wb || [wa, wb].iter().any(|w| [s, la, lb].contains(w)) {
        return false;
    }
    let Some(&apex) = others.iter().find(|&&o| o != ea && o != eb) else {
        return false;
    };
    let mut cliffs = vec![wa, wb];
    cliffs.sort_unstable();
    if faces_on(body, apex) != Some(cliffs) {
        return false;
    }
    let plane = |f: FaceId| {
        body.face(f).and_then(|x| match x.surface() {
            Surface::Plane(p) => Some(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
            _ => None,
        })
    };
    let (Some(n), Some(_), Some(_)) = (plane(s), plane(wa), plane(wb)) else {
        return false;
    };
    let Some(EdgeShape::Curve {
        curve: Curve::Line(line),
        ..
    }) = body.edge(apex).map(|e| e.shape().clone())
    else {
        return false;
    };
    line.direction()
        .normalized()
        .is_some_and(|d| Vec3::from(d).dot(n).abs() <= APEX)
}

/// At an end vertex whose other edges are `others`, for the round on `supports`: the faces
/// round the vertex from support 0 to support 1, each next to the last along one of `others`
/// and every one of `others` taken once, and the edges between them in turn (the pin's end
/// faces between the corner's two side edges, `make_nx1_corner_topology`). One face for a
/// corner of two other edges, two for three (row `BL14h`), more where a plane cuts the
/// corner between them (row `PF976`). `None` for any other corner: a face met twice, an edge
/// left over, or an end face that is a support.
pub(crate) fn faces_round(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<(Vec<FaceId>, Vec<EdgeId>)> {
    let faces = |e: EdgeId| -> Option<[FaceId; 2]> {
        let fs: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
        let pair: [FaceId; 2] = fs.try_into().ok()?;
        (pair[0] != pair[1]).then_some(pair)
    };
    let pairs = others
        .iter()
        .map(|&e| Some((e, faces(e)?)))
        .collect::<Option<Vec<_>>>()?;
    let [s0, s1] = supports;
    let mut used = vec![false; pairs.len()];
    let mut path: Vec<FaceId> = Vec::with_capacity(pairs.len());
    let mut between = Vec::with_capacity(pairs.len());
    let mut face = s0;
    loop {
        // the one edge not yet taken on `face`
        let mut found = None;
        for (i, (_, p)) in pairs.iter().enumerate() {
            if !used.get(i).copied().unwrap_or(true) && p.contains(&face) {
                if found.is_some() {
                    return None;
                }
                found = Some(i);
            }
        }
        let i = found?;
        *used.get_mut(i)? = true;
        let &(edge, [a, b]) = pairs.get(i)?;
        let next = if a == face { b } else { a };
        if next == s1 {
            break;
        }
        if next == s0 || path.contains(&next) {
            return None;
        }
        if !path.is_empty() {
            between.push(edge);
        }
        path.push(next);
        face = next;
    }
    if used.contains(&false) || path.is_empty() {
        return None;
    }
    Some((path, between))
}

/// The two end faces `[F, G]` of a corner of three other edges and the edge they share
/// (row `BL14h`, [`faces_round`]'s two-face case), in the supports' order.
pub(crate) fn two_end_faces(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<(EdgeId, [FaceId; 2])> {
    if others.len() != 3 {
        return None;
    }
    let (faces, edges) = faces_round(body, others, supports)?;
    match (faces.as_slice(), edges.as_slice()) {
        (&[f, g], &[x]) => Some((x, [f, g])),
        _ => None,
    }
}

/// The end faces `[F, G]` the rails leave onto and the edges between them, where faces stand
/// between `F` and `G` too (row `PF976`; [`faces_round`] with two faces or more).
pub(crate) fn end_faces(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
) -> Option<(Vec<EdgeId>, [FaceId; 2])> {
    let (faces, edges) = faces_round(body, others, supports)?;
    let ends = [*faces.first()?, *faces.last()?];
    (faces.len() >= 2).then_some((edges, ends))
}

/// The end faces a round's cut crosses in turn at an end vertex, from rail 0's end to rail
/// 1's: the faces round the vertex ([`faces_round`]; one, two or more), with the face a rail
/// leaves onto past the first or the last of them added at that side, each with the edge it
/// shares with its neighbour (rows `BL16-cove` and `PF953`: a rail runs past its end face onto
/// the face beyond; the pin's Nx1 end on an end face that holds neither side edge alone,
/// `finish_nx1_end`). `onto` is the faces the rails leave onto, in the supports' order. `None`
/// where a rail leaves onto any other face, or where neither runs past.
pub(crate) fn end_chain(
    body: &Brep,
    others: &[EdgeId],
    supports: [FaceId; 2],
    onto: [FaceId; 2],
) -> Option<(Vec<FaceId>, Vec<EdgeId>)> {
    let (round, between) = faces_round(body, others, supports)?;
    let (f, g) = (*round.first()?, *round.last()?);
    let beyond = |h: FaceId| !round.contains(&h) && !supports.contains(&h);
    let [a, b] = onto;
    let (mut faces, mut edges) = (
        Vec::with_capacity(round.len() + 2),
        Vec::with_capacity(round.len() + 1),
    );
    if beyond(a) {
        faces.push(a);
        edges.push(shared_edge(body, a, f)?);
    } else if a != f {
        return None;
    }
    faces.extend_from_slice(&round);
    edges.extend_from_slice(&between);
    if beyond(b) {
        faces.push(b);
        edges.push(shared_edge(body, g, b)?);
    } else if b != g {
        return None;
    }
    (faces.len() > round.len()).then_some((faces, edges))
}

/// The one edge faces `f` and `g` share, `None` for none or more.
pub(crate) fn shared_edge(body: &Brep, f: FaceId, g: FaceId) -> Option<EdgeId> {
    let mut found = None;
    for lp in body.face(f)?.loops() {
        for u in lp.uses() {
            let edge = u.edge();
            if found == Some(edge.id()) || !edge.fins().any(|fin| fin.face == g) {
                continue;
            }
            if found.is_some() {
                return None;
            }
            found = Some(edge.id());
        }
    }
    found
}

/// Whether `e` is a line between two plane faces (its round a cylinder).
pub(crate) fn plane_round(body: &Brep, e: EdgeId) -> bool {
    let Some(edge) = body.edge(e) else {
        return false;
    };
    let line = matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    );
    let fins: Vec<_> = edge.fins().collect();
    line && fins.len() == 2
        && fins.iter().all(|f| {
            body.face(f.face)
                .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        })
}

/// One round's setback at a corner ([`setbacks`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeSetback {
    /// The round's edge.
    pub edge: EdgeId,
    /// The least distance along the edge at which its section clears the rails of the
    /// edges beside it.
    pub least: Length,
    /// The default distance.
    pub default: Length,
    /// The distance taken: the asked one ([`BlendOptions::setbacks`]), else the default.
    pub chosen: Length,
    /// The round's two supports, in the edge's fin order.
    pub faces: [FaceId; 2],
    /// The rail ends at the chosen distance, on each support: the hole's corners there.
    pub section: [Point3; 2],
}

/// Why [`setbacks`] gives no distances.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SetbackError {
    /// The edge is not a line in the body, or not between two faces.
    NotLine {
        /// The edge.
        edge: EdgeId,
    },
    /// A face at the corner is not a plane.
    NotPlanar {
        /// The face.
        face: FaceId,
    },
    /// A face's corner at the vertex is not between two edges of the vertex, or its angle
    /// there is not inside `(0, π)`.
    FaceCorner {
        /// The face.
        face: FaceId,
    },
    /// The corner's vertex is not in the body.
    NoVertex {
        /// The vertex.
        vertex: VertexId,
    },
    /// The round's edge has no planned size.
    NoSize {
        /// The edge.
        edge: EdgeId,
    },
    /// The asked setback is shorter than the least.
    TooShort {
        /// The edge.
        edge: EdgeId,
        /// The least.
        least: Length,
    },
    /// The asked setback reaches past the edge's room: its length less the far end's claim
    /// (the setback asked there, or where the far corner's rails cut the round) and the fit
    /// margin (the pin's `SetbackTooLong`, #13649).
    TooLong {
        /// The edge.
        edge: EdgeId,
        /// The largest setback that fits.
        largest: Length,
    },
    /// The round's size gives no rail at the corner's wedge.
    Size {
        /// The edge.
        edge: EdgeId,
        /// Why.
        cause: SizeError,
    },
    /// The round's law is not linear along the edge, so its rail is no straight line and
    /// the least has no closed form (research 80 `BL17c`, Open).
    LawNotLinear {
        /// The edge.
        edge: EdgeId,
    },
    /// The round's section never clears the rail of the edge beside it: the rails run
    /// apart along the edges.
    NeverClears {
        /// The round's edge.
        edge: EdgeId,
        /// The edge beside it.
        beside: EdgeId,
    },
}

impl SetbackError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooShort { .. } | Self::TooLong { .. } | Self::NeverClears { .. } => {
                ErrorKind::Refused
            }
            Self::Size { cause, .. } => cause.kind(),
            _ => ErrorKind::Unsupported,
        }
    }
}

impl fmt::Display for SetbackError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotLine { .. } => write!(f, "the edge is not a line between two faces"),
            Self::NotPlanar { .. } => write!(f, "the face at the corner is not a plane"),
            Self::FaceCorner { .. } => {
                write!(f, "the face has no convex corner at the vertex")
            }
            Self::NoVertex { .. } => write!(f, "the vertex is not in the body"),
            Self::NoSize { .. } => write!(f, "the edge has no planned size"),
            Self::TooShort { least, .. } => write!(
                f,
                "the setback asked along the edge is under the least, {} mm",
                least.mm()
            ),
            Self::TooLong { largest, .. } => write!(
                f,
                "the setback asked along the edge reaches past its room: at most {} mm fits",
                largest.mm()
            ),
            Self::Size { cause, .. } => {
                write!(f, "the size along the edge gives no rail: {cause}")
            }
            Self::LawNotLinear { .. } => {
                write!(f, "the law along the edge is not linear")
            }
            Self::NeverClears { .. } => write!(
                f,
                "the round along the edge never clears the rail of the neighbouring edge"
            ),
        }
    }
}

impl std::error::Error for SetbackError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Size { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

/// The unit direction of line edge `e` away from its end `v`, and its faces: a line, or a
/// NURBS curve proved to lie on one ([`crate::flat::line_of`], row `PT12`).
fn away(body: &Brep, e: EdgeId, v: VertexId) -> Result<(Vec3, [FaceId; 2]), SetbackError> {
    let bad = SetbackError::NotLine { edge: e };
    let edge = body.edge(e).ok_or(bad)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(bad);
    };
    let tol = body.resolution().approx().mm();
    if crate::flat::line_of(curve, *interval, tol).is_none() {
        return Err(bad);
    }
    let [a, b] = edge.ends();
    let (from, to) = if a == v { (a, b) } else { (b, a) };
    let p = |x: VertexId| body.vertex(x).map(scx_brep::Vertex::point);
    let (Some(p0), Some(p1)) = (p(from), p(to)) else {
        return Err(bad);
    };
    let dir = (p1 - p0).normalized().ok_or(bad)?.as_vec();
    let fins: Vec<_> = edge.fins().collect();
    let [f0, f1] = fins.as_slice() else {
        return Err(bad);
    };
    Ok((dir, [f0.face, f1.face]))
}

/// The edge of `face` other than `e` that ends at `v`.
fn beside(body: &Brep, face: FaceId, e: EdgeId, v: VertexId) -> Result<EdgeId, SetbackError> {
    let bad = SetbackError::FaceCorner { face };
    let f = body.face(face).ok_or(bad)?;
    let mut found = None;
    for u in f.uses() {
        let x = u.edge().id();
        if x != e && (u.start().id() == v || u.end().id() == v) {
            if found.is_some_and(|y| y != x) {
                return Err(bad);
            }
            found = Some(x);
        }
    }
    found.ok_or(bad)
}

/// The setback of each round at `corner` of `plan` (planned from `asks` on `body`), in
/// closed form for plane rounds on line edges (module doc).
///
/// # Errors
///
/// [`SetbackError::NotLine`], [`SetbackError::NotPlanar`] and [`SetbackError::FaceCorner`]
/// where the closed form does not hold; [`SetbackError::NoSize`] for a round the plan does
/// not hold; [`SetbackError::TooShort`] for an asked setback under the least, and
/// [`SetbackError::TooLong`] for one past the edge's room ([`room`]).
pub fn setbacks(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<Vec<EdgeSetback>, SetbackError> {
    // beside a curved face (#2343): its own setbacks, where the corner is in its terms
    if let Some(c) = curved::curved_setbacks(body, plan, asks, corner, opts)? {
        return Ok(c.ends.into_iter().map(|e| e.set).collect());
    }
    let v = corner.vertex();
    let blended = corner.blended();
    let at = body
        .vertex(v)
        .map(scx_brep::Vertex::point)
        .ok_or(SetbackError::NoVertex { vertex: v })?;
    let mut out = Vec::with_capacity(blended.len());
    for &e in blended {
        let Clearing {
            along: a,
            faces,
            rails: mine,
            least,
            into,
        } = clearing(body, plan, asks, blended, e, v)?;
        let r = mine.radius;
        let default = (1.5 * r).max(least + 0.25 * r);
        let chosen = match opts.asked(e, v) {
            Some(d) if !(d.mm() >= least * (1.0 - 1e-12)) => {
                return Err(SetbackError::TooShort {
                    edge: e,
                    least: Length::from_mm(least),
                });
            }
            Some(d) => {
                let largest = room(body, plan, asks, opts, e, v)?;
                if !(d.mm() <= largest) {
                    return Err(SetbackError::TooLong {
                        edge: e,
                        largest: Length::from_mm(largest),
                    });
                }
                d.mm()
            }
            None => default,
        };
        let foot = at + a * chosen;
        let [p0, p1] = [0, 1].map(|k| {
            let [al, be] = mine.line.get(k).copied().unwrap_or([0.0; 2]);
            foot + into.get(k).copied().unwrap_or(a) * (al + be * chosen)
        });
        out.push(EdgeSetback {
            edge: e,
            least: Length::from_mm(least),
            default: Length::from_mm(default),
            chosen: Length::from_mm(chosen),
            faces,
            section: [p0, p1],
        });
    }
    Ok(out)
}

/// Round `e` at its end `v`, cleared of the edges beside it ([`clearing`]).
struct Clearing {
    /// The unit direction of `e` away from `v`.
    along: Vec3,
    /// Its faces, in fin order.
    faces: [FaceId; 2],
    /// Its rails at `v`.
    rails: Rails,
    /// The least setback along `e` at which its section clears the rails of the edges
    /// beside it on its faces.
    least: f64,
    /// On each face, the unit direction into it square to `e`.
    into: [Vec3; 2],
}

/// The least setback of round `e` at its end `v`, where `blended` are the rounds there
/// (module doc): on each face, where `e`'s rail meets the rail of the edge beside it, zero
/// for a sharp edge.
fn clearing(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    blended: &[EdgeId],
    e: EdgeId,
    v: VertexId,
) -> Result<Clearing, SetbackError> {
    // each edge's rails at `v`: per face (fin order), the rail's distance from the edge
    // `x` along it as `alpha + beta x`, and the round's radius at `v`; zero for a sharp edge
    let rails = |e: EdgeId| rails_at(body, plan, asks, blended, e, v);
    let (a, faces) = away(body, e, v)?;
    let mine = rails(e)?;
    let mut least = 0.0_f64;
    let mut into = [Vec3::new(0.0, 0.0, 0.0); 2];
    for ((slot, face), [ai, bi]) in into.iter_mut().zip(faces).zip(mine.line) {
        if !body
            .face(face)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
        {
            return Err(SetbackError::NotPlanar { face });
        }
        let j = beside(body, face, e, v)?;
        let (b, _) = away(body, j, v)?;
        let cos = a.dot(b);
        let sin = a.cross(b).length();
        if !(sin > 1e-9) {
            return Err(SetbackError::FaceCorner { face });
        }
        // the rail of `e` meets the rail of `j` on this face where
        // `x sin - rho_e(x) cos = rho_j(y)`, `y = x cos + rho_e(x) sin` along `j`:
        // linear in `x`, the constant rails' `(rho_j + rho_e cos) / sin`
        let theirs = rails(j)?;
        let [aj, bj] = theirs.on(face).ok_or(SetbackError::FaceCorner { face })?;
        let slope = sin - bi * cos - bj * cos - bj * bi * sin;
        let reach = aj + ai * cos + bj * ai * sin;
        if !(slope > 1e-12) {
            return Err(SetbackError::NeverClears { edge: e, beside: j });
        }
        least = least.max(reach / slope);
        // the rail lies on the face: past the edge's line from `j` where the angle is reflex
        *slot = into_face(body, face, e, v)?;
    }
    Ok(Clearing {
        along: a,
        faces,
        rails: mine,
        least,
        into,
    })
}

/// How many of an edge's tolerances a setback keeps short of its room ([`room`]): the
/// bound is open, as a refusal's fit size is (the pin's fit margin).
const ROOM_MARGIN: f64 = 1000.0;

/// The largest setback that may be asked along line round `e` at its end `v` (the pin's
/// `overlap_largest` and its far cut, #13649): the edge's length less the far end's claim
/// on it and [`ROOM_MARGIN`] of the edge's tolerances. The far end claims the setback asked
/// there; else where the far corner's rails cut `e`'s round, the least setback there
/// ([`clearing`] at the far vertex, zero where its faces open past square or it has no
/// closed form). A closed edge has no far end.
pub(crate) fn room(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    e: EdgeId,
    v: VertexId,
) -> Result<f64, SetbackError> {
    let edge = body.edge(e).ok_or(SetbackError::NotLine { edge: e })?;
    let [a, b] = edge.ends();
    let far = if a == v { b } else { a };
    let point = |x: VertexId| {
        body.vertex(x)
            .map(scx_brep::Vertex::point)
            .ok_or(SetbackError::NoVertex { vertex: x })
    };
    let length = (point(far)? - point(v)?).length();
    let claim = if far == v {
        0.0
    } else if let Some(d) = opts.asked(e, far) {
        d.mm()
    } else {
        plan.corners()
            .iter()
            .find(|c| c.vertex() == far)
            .and_then(|c| clearing(body, plan, asks, c.blended(), e, far).ok())
            .map_or(0.0, |c| c.least)
    };
    Ok(length - claim - ROOM_MARGIN * crate::chain::accuracy(body, edge))
}

/// An edge's rails at a corner: on each face (fin order) the rail's distance from the edge
/// at `x` along it from the vertex, `alpha + beta x`, and the round's radius at the vertex
/// (the default setback's scale).
struct Rails {
    faces: [FaceId; 2],
    line: [[f64; 2]; 2],
    radius: f64,
}

impl Rails {
    /// The rail on `face`.
    fn on(&self, face: FaceId) -> Option<[f64; 2]> {
        self.faces
            .iter()
            .zip(self.line)
            .find_map(|(f, l)| (*f == face).then_some(l))
    }
}

/// The rails of edge `e` at its end `v`, per face (fin order): a round's of `blended`
/// ([`rails_of`], at the wedge its faces' other edges at `v` span), zero for a sharp edge.
fn rails_at(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    blended: &[EdgeId],
    e: EdgeId,
    v: VertexId,
) -> Result<Rails, SetbackError> {
    let (_, faces) = away(body, e, v)?;
    if !blended.contains(&e) {
        return Ok(Rails {
            faces,
            line: [[0.0; 2]; 2],
            radius: 0.0,
        });
    }
    let ask = ask_of(plan, asks, e).ok_or(SetbackError::NoSize { edge: e })?;
    let mut w = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (slot, face) in w.iter_mut().zip(faces) {
        *slot = into_face(body, face, e, v)?;
    }
    let phi = fmath::acos(w[0].dot(w[1]).clamp(-1.0, 1.0));
    rails_of(body, e, v, ask, faces, phi)
}

/// The rails of round `e` (asked by `ask`) at its end `v`, between planes `faces` meeting
/// at the wedge `phi` (module docs): a size's setbacks at the wedge ([`Size::at_wedge`](crate::Size::at_wedge)),
/// constant along the line; a law's run linearly from its value at `v` to its value at the
/// edge's other end, where the law's piece on the edge is linear.
fn rails_of(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    ask: &BlendAsk,
    faces: [FaceId; 2],
    phi: f64,
) -> Result<Rails, SetbackError> {
    let size = |cause| SetbackError::Size { edge: e, cause };
    let Size::Law(law) = &ask.size else {
        let at = ask
            .size
            .at_wedge(e, faces, phi, ask.section)
            .map_err(size)?;
        let [d0, d1] = at.setbacks;
        return Ok(Rails {
            faces,
            line: [[d0, 0.0], [d1, 0.0]],
            radius: at.offsets[0].max(at.offsets[1]),
        });
    };
    let edge = body.edge(e).ok_or(SetbackError::NotLine { edge: e })?;
    let ends = edge.ends();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return Err(SetbackError::NotLine { edge: e });
    };
    let [ta, tb] = [interval.min(), interval.max()];
    // the piece of the law on this edge, over its parameter
    let law = law.on(e, [ta, tb], ends).map_err(size)?;
    // a polynomial in Bernstein form is linear where its values step evenly
    let vals = law.values();
    let (Some(&first), Some(&last)) = (vals.first(), vals.last()) else {
        return Err(SetbackError::LawNotLinear { edge: e });
    };
    let n = vals.len().saturating_sub(1).max(1) as f64;
    let tol = 1e-12 * vals.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let linear = vals
        .iter()
        .enumerate()
        .all(|(i, x)| (x - (first + (last - first) * i as f64 / n)).abs() <= tol);
    if !linear {
        return Err(SetbackError::LawNotLinear { edge: e });
    }
    let [p0, p1] = ends.map(|x| body.vertex(x).map(scx_brep::Vertex::point));
    let (Some(p0), Some(p1)) = (p0, p1) else {
        return Err(SetbackError::NotLine { edge: e });
    };
    let length = (p1 - p0).length();
    let (here, there) = if ends[0] == v {
        (law.at(ta), law.at(tb))
    } else {
        (law.at(tb), law.at(ta))
    };
    if !(here.is_finite() && here > 0.0 && length > 0.0) {
        return Err(size(SizeError::LawNotPositive { edge: e, low: here }));
    }
    // the rail and the radius are each a fixed multiple of the law's value at the wedge
    // (crate::size): a radius `r` lies `r cot(phi/2)` back; a chord width `w`, `w / 2 sin(phi/2)`
    if !(phi.is_finite() && phi > 0.0 && phi <= core::f64::consts::PI) {
        return Err(size(SizeError::NoWedge {
            edge: e,
            wedge: phi,
        }));
    }
    let half_tan = fmath::tan(0.5 * phi);
    let (k, kr) = match law.measure() {
        Measure::Radius => (1.0 / half_tan, 1.0),
        Measure::ChordWidth => {
            let k = 1.0 / (2.0 * fmath::sin(0.5 * phi));
            (k, k * half_tan)
        }
    };
    let slope = (there - here) / length * k;
    Ok(Rails {
        faces,
        line: [[here * k, slope]; 2],
        radius: here * kr,
    })
}

/// Why a built corner's closed form does not close.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CornerError {
    /// A face at the corner is not a cylinder on line rails, or ends there otherwise.
    NotCylinder {
        /// The round's edge.
        edge: EdgeId,
    },
    /// A face at a chamfer's corner is not a plane.
    NotPlane {
        /// The chamfer's edge.
        edge: EdgeId,
    },
    /// The faces at the corner are not the ones its route names.
    Faces,
    /// No ball of the rounds' radius touches the corner's three faces: their offsets do not
    /// meet by the vertex, or where they do is not proved (row `PF898`).
    NoBall,
    /// The rounds' axes do not meet within the reach: their gap.
    AxesApart {
        /// The gap, in mm.
        gap: f64,
    },
    /// A rail does not cross the corner's plane, or crosses it outside its run.
    Trim {
        /// The round's edge.
        edge: EdgeId,
    },
    /// Two rounds turn so near straight that where their axes meet is not certified within
    /// the reach (row `BL39`): the sine of their turn and the bound on the meet's drift along
    /// them, in mm.
    NearStraight {
        /// The sine of the angle between the axes.
        sine: f64,
        /// The bound on the meet's drift along the axes, in mm.
        drift: f64,
    },
    /// Two rails that should end at one point do not: their gap.
    Apart {
        /// The gap, in mm.
        gap: f64,
    },
    /// The ball's feet are not inside one open hemisphere.
    Wide,
    /// A rib or ball has no closed-form curve or surface.
    Shape,
    /// A rib has no closed-form pcurve.
    Pcurve(PcurveError),
    /// A face at a turn of curved supports is not its blend's net (row `BL9n`).
    NotNet {
        /// The round's edge.
        edge: EdgeId,
    },
    /// The curve two chamfer faces meet in leaves one of them, a flat ring between two
    /// circles, before it is across (row `PF901`).
    Leaves {
        /// The chamfer's edge.
        edge: EdgeId,
    },
    /// The general intersector refuses the two nets, or no branch joins the mitre's ends
    /// certified to the resolution's approximation tolerance (row `BL9n`).
    Trace(SsiError),
    /// The mitre of a cylinder and a torus round on one plane support (row `BL54d`) is not
    /// fitted within half the resolutions approximation tolerance: the fits certified
    /// bound, in mm (infinite where the fit refused).
    Fit {
        /// The bound, in mm.
        bound: f64,
    },
    /// Two plane rounds in the tangent tee (row `PF1004`, [`analytic::tangent_tee`]) whose
    /// closed-form section is not answered within a sixteenth of the tolerance: the rounding
    /// of its control points is not bounded so, or its crossings with the faces' boxes are
    /// not isolated. The pin's march finds no curve there (`SurfIntFailure`).
    ///
    /// [`analytic::tangent_tee`]: scx_ssi::analytic::tangent_tee
    TeeUnanswered,
    /// Two plane rounds in the tangent tee (row `PF1004`) whose section holds not exactly one
    /// run from the side point to the shared rails' crossing between both rounds' rails: how
    /// many it holds.
    TeeRuns {
        /// The runs that qualify.
        runs: usize,
    },
    /// A Mixed corner (row `BL65`, [`CornerRoute::RailsCross`]) has no closed-form edges.
    Mixed(MixedError),
    /// A Mixed corner's Coons patch, or a pcurve fitted on it, is not made within the
    /// resolution (row `BL65`).
    Patch,
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
}

impl fmt::Display for CornerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotCylinder { .. } => write!(f, "the round of the edge is not a cylinder"),
            Self::NotPlane { .. } => write!(f, "the chamfer of the edge is not a plane"),
            Self::Faces => write!(f, "the faces at the corner are not its route's"),
            Self::NoBall => f.write_str("no ball touches the corner's three faces"),
            Self::AxesApart { gap } => write!(f, "the rounds' axes pass {gap} mm apart"),
            Self::Trim { .. } => write!(f, "a rail of the edge does not cross the corner"),
            Self::NearStraight { sine, drift } => write!(
                f,
                "the rounds turn by a sine of {sine:e}: their meet may drift {drift:e} mm along them"
            ),
            Self::Apart { gap } => write!(f, "two rail ends are {gap} mm apart"),
            Self::Wide => write!(f, "the ball's feet span a hemisphere"),
            Self::Shape => write!(f, "a rib or ball has no closed form"),
            Self::Pcurve(c) => write!(f, "a rib has no closed-form pcurve: {c}"),
            Self::NotNet { .. } => write!(f, "the face of the edge is not a net"),
            Self::Leaves { .. } => write!(
                f,
                "the mitre of two chamfers leaves the face of the edge between its ends"
            ),
            Self::Trace(c) => write!(f, "the mitre of two nets is not traced: {c}"),
            Self::Fit { bound } => write!(
                f,
                "the mitre of two rounds is fitted only within {bound:e} mm"
            ),
            Self::TeeUnanswered => {
                f.write_str("the section of the two rounds is not answered in closed form")
            }
            Self::TeeRuns { runs } => write!(
                f,
                "the section of the two rounds holds {runs} runs between their ends, not one"
            ),
            Self::Mixed(c) => write!(f, "the Mixed corner has no closed-form edges: {c}"),
            Self::Patch => write!(f, "the Mixed corner's patch or a pcurve on it is not made"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

impl std::error::Error for CornerError {}

/// A face the corner adds: its surface and its loop of the corner's ribs, by slot, each with
/// its pcurve on the face.
pub(crate) struct CornerFace {
    pub(crate) vertex: VertexId,
    pub(crate) surface: Surface,
    pub(crate) ribs: Vec<(usize, Curve2)>,
    /// The blend face (chain, run, end) it sits beside.
    pub(crate) like: (usize, usize, usize),
    /// Where it reads its sides from.
    pub(crate) sides: SidesFrom,
    /// New edges it meets a support face on (a suitcase's top circle, a split apex's ridge
    /// lines), in the loop's gap there between two rails' ends.
    pub(crate) contacts: Vec<Contact>,
    /// Ribs it shares with another face of the same corner (a split apex's sphere ends of
    /// its ridge round, row `BL29c`), by slot: made by the first face that names them.
    pub(crate) seams: Vec<Seam>,
    /// Whether the loop passes its surface's pole where two of its ribs meet (a swept turn's
    /// horn torus, row `PT8b`): a collapsed edge there, its use the pole's line in uv.
    pub(crate) pole: bool,
}

/// Where a corner face reads its sides from: where its normal agrees with a neighbour's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SidesFrom {
    /// The blend face `like` across its rib there.
    Rib,
    /// The support face of its first contact, across that contact.
    Contact,
}

/// A rib between two faces of one corner, at `slot` past its rounds' slots: its curve over
/// `over`.
pub(crate) struct Seam {
    pub(crate) slot: usize,
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
}

/// A corner face's new edge on a support face: its curve over `over`, and its pcurves on
/// the corner face and on the support.
pub(crate) struct Contact {
    pub(crate) face: FaceId,
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) on_corner: Curve2,
    pub(crate) on_face: Curve2,
}

/// A face end at the corner: chain, run, end.
pub(crate) type At = (usize, usize, usize);

/// The face ends at vertex `v`, in chain and run order.
pub(crate) fn ends_at(all: &[Vec<BlendFace>], v: VertexId) -> Vec<At> {
    let mut out = Vec::new();
    for (c, faces) in all.iter().enumerate() {
        for (r, f) in faces.iter().enumerate() {
            for (k, end) in f.ends.iter().enumerate() {
                if matches!(end, FaceEnd::Corner { vertex } if *vertex == v) {
                    out.push((c, r, k));
                }
            }
        }
    }
    out
}

pub(crate) fn face_at(all: &mut [Vec<BlendFace>], at: At) -> Result<&mut BlendFace, CornerError> {
    all.get_mut(at.0)
        .and_then(|f| f.get_mut(at.1))
        .ok_or(CornerError::Faces)
}

/// The cylinder of a face, and its axis direction toward its end `k`.
fn axis(f: &BlendFace, k: usize) -> Result<(scx_surface::Cylinder, Vec3), CornerError> {
    let bad = CornerError::NotCylinder { edge: f.edge };
    let Some(ExactRound::Cylinder(c)) = f.exact else {
        return Err(bad);
    };
    let rail = &f.rails[0];
    let Curve::Line(l) = &rail.curve else {
        return Err(bad);
    };
    let (lo, hi) = (rail.over.min(), rail.over.max());
    let toward = if k == 0 {
        l.point(lo) - l.point(hi)
    } else {
        l.point(hi) - l.point(lo)
    };
    let z = c.frame().z().as_vec();
    Ok((c, if toward.dot(z) >= 0.0 { z } else { -z }))
}

/// The point nearest the lines `(o_i, z_i)` (unit `z_i`) in least squares, and its largest
/// distance from one of them.
fn meet(lines: &[(Point3, Vec3)]) -> Option<(Point3, f64)> {
    // sum (I - z z^T) c = sum (I - z z^T) o, M symmetric: its columns are its rows
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for (o, z) in lines {
        let o = *o - Point3::ORIGIN;
        c0 = c0 + Vec3::new(1.0, 0.0, 0.0) - *z * z.x;
        c1 = c1 + Vec3::new(0.0, 1.0, 0.0) - *z * z.y;
        c2 = c2 + Vec3::new(0.0, 0.0, 1.0) - *z * z.z;
        rhs = rhs + o - *z * z.dot(o);
    }
    // Cramer's rule by triple products
    let d = c0.dot(c1.cross(c2));
    if !(d.abs() > 1e-12) {
        return None;
    }
    let p = Point3::new(
        rhs.dot(c1.cross(c2)) / d,
        c0.dot(rhs.cross(c2)) / d,
        c0.dot(c1.cross(rhs)) / d,
    );
    let gap = lines
        .iter()
        .map(|(o, z)| {
            let w = p - *o;
            (w - *z * w.dot(*z)).length()
        })
        .fold(0.0, f64::max);
    Some((p, gap))
}

/// Where two lines meet near a corner ([`meet_two`]).
#[derive(Debug, Clone, Copy)]
struct Meet {
    /// The midpoint of the lines' closest points.
    point: Point3,
    /// The distance between those points.
    gap: f64,
    /// The sine of the angle between the lines.
    sine: f64,
    /// A bound on how far along the lines `point` may stand from the exact meet: the gap and
    /// the rounding of the inputs' scale, over the sine.
    drift: f64,
}

/// The meet of two lines `(o_i, z_i)` (unit `z_i`) near point `near` (row BL39). Each line's
/// origin is first moved to its foot of `near`, so the solve works on the short vector
/// between the feet; the closest points then follow in closed form with one division by the
/// squared sine, an error of order the rounding over the sine. (The normal equations of
/// [`meet`] square that: their determinant is `2 sin² θ`, which at a near-straight turn loses
/// the meet's place along the axes by millimetres.)
fn meet_two(near: Point3, [(oa, za), (ob, zb)]: [(Point3, Vec3); 2]) -> Option<Meet> {
    let pa = oa + za * za.dot(near - oa);
    let pb = ob + zb * zb.dot(near - ob);
    let c = za.cross(zb);
    let s2 = c.dot(c);
    if !(s2 > 0.0) {
        return None;
    }
    let w = pb - pa;
    let ta = w.cross(zb).dot(c) / s2;
    let tb = w.cross(za).dot(c) / s2;
    let (qa, qb) = (pa + za * ta, pb + zb * tb);
    let gap = (qb - qa).length();
    let point = qa + (qb - qa) * 0.5;
    let sine = s2.sqrt();
    let scale = (near - Point3::ORIGIN).length() + w.length() + ta.abs().max(tb.abs());
    let drift = (gap + 8.0 * f64::EPSILON * scale) / sine;
    Some(Meet {
        point,
        gap,
        sine,
        drift,
    })
}

/// Moves rail end `k` of `rail` (a line, by the spine parameter) to where it crosses the
/// plane through `q` normal to `n`, and rebuilds its pcurves there.
pub(crate) fn trim_rail(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    q: Point3,
    n: Vec3,
    res: Resolution,
    edge: EdgeId,
) -> Result<Point3, CornerError> {
    let bad = CornerError::Trim { edge };
    let Curve::Line(l) = &rail.curve else {
        return Err(bad);
    };
    let along = n.dot(l.direction());
    if !(along.abs() > 1e-12) || !rail.closed_form {
        return Err(bad);
    }
    let t = n.dot(q - l.origin()) / along;
    trim_rail_at(body, surface, rail, k, t, res, edge)
}

/// Moves rail end `k` of line rail `rail` to spine parameter `t`, and rebuilds its
/// pcurves there.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trim_rail_at(
    body: &Brep,
    surface: &Surface,
    rail: &mut FaceRail,
    k: usize,
    t: f64,
    res: Resolution,
    edge: EdgeId,
) -> Result<Point3, CornerError> {
    let bad = CornerError::Trim { edge };
    if !rail.closed_form || !matches!(rail.curve, Curve::Line(_)) {
        return Err(bad);
    }
    let over = if k == 0 {
        Extent1d::new(t, rail.over.max())
    } else {
        Extent1d::new(rail.over.min(), t)
    }
    .filter(|x| x.length() > 0.0)
    .ok_or(bad)?;
    let support = body.face(rail.face).ok_or(bad)?.surface();
    rail.on_blend = pcurve_of(&rail.curve, surface, over, res).map_err(CornerError::Pcurve)?;
    rail.on_support = pcurve_of(&rail.curve, support, over, res).map_err(CornerError::Pcurve)?;
    rail.over = over;
    Ok(rail.curve.point(t))
}

/// The rib of `curve` over `over` on blend face `f`.
pub(crate) fn rib_on(
    f: &BlendFace,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
) -> Result<Rib, CornerError> {
    Ok(Rib {
        grown: None,
        curve: curve.clone(),
        over,
        on_blend: pcurve_of(curve, &f.surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: None,
        sampled: None,
    })
}

/// The arc `[s, s + d]` of a closed curve from parameter `a` to `b` the short way, `d < π`.
pub(crate) fn short_arc(a: f64, b: f64) -> Option<Extent1d> {
    let tau = core::f64::consts::TAU;
    let d = (b - a).rem_euclid(tau);
    let (s, d) = if d <= core::f64::consts::PI {
        (a, d)
    } else {
        (b, tau - d)
    };
    Extent1d::new(s, s + d).filter(|x| x.length() > 0.0)
}

/// Whether faces `[a, b]` share a support that is not a plane (row `NP1`).
fn curved_shared(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    [a, b]: [At; 2],
) -> Result<bool, CornerError> {
    let on_b: Vec<FaceId> = face_at(all, b)?.rails.iter().map(|r| r.face).collect();
    Ok(face_at(all, a)?
        .rails
        .iter()
        .find(|r| on_b.contains(&r.face))
        .and_then(|r| body.face(r.face))
        .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_))))
}

/// Whether faces `[a, b]` have a rail on one support face.
fn shares_support(all: &mut [Vec<BlendFace>], [a, b]: [At; 2]) -> Result<bool, CornerError> {
    let on_a: Vec<FaceId> = face_at(all, a)?.rails.iter().map(|r| r.face).collect();
    Ok(face_at(all, b)?
        .rails
        .iter()
        .any(|r| on_a.contains(&r.face)))
}

/// Solves a mitre at `v`: trims both rounds' rails at their bisector plane and ends both on
/// the one ellipse they meet in there; two plane rounds of unequal radii on one support,
/// whose axes pass apart, on their intersection ([`crate::turn::exact_mitre`], row `PF933`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let at = ends_at(all, v);
    let [a, b] = at.as_slice() else {
        return Err(CornerError::Faces);
    };
    let (a, b) = (*a, *b);
    if let (Some(pa), Some(pb)) = (plane_of(face_at(all, a)?), plane_of(face_at(all, b)?)) {
        return chord_mitre(body, all, v, [a, b], [pa, pb], reach, res);
    }
    // two nets (chamfers or chords on curved supports, row `BL9n`)
    if face_at(all, a)?.exact.is_none() && face_at(all, b)?.exact.is_none() {
        return crate::turn::net_mitre(body, all, v, [a, b], reach, res, budget, stop);
    }
    // an analytic chamfer and a net: met on the analytic one's surface where their side
    // rails leave at one point (SolidCraft #19691), else stepped where they share no
    // support or their rails reach the sharp edge apart (rows `PF528`, `PF962`)
    if face_at(all, a)?.exact.is_none() != face_at(all, b)?.exact.is_none() {
        if let Ok([xa, xb]) = crate::turn::side_ends(all, [a, b])
            && (xa - xb).length() <= reach
        {
            return crate::turn::net_mitre(body, all, v, [a, b], reach, res, budget, stop);
        }
        return crate::turn::stepped_mitre(body, all, v, [a, b], reach, res, budget, stop);
    }
    // two analytic chamfers, or two analytic rounds on one curved support (rows `PF901`,
    // `NP1`)
    if let (Some(ea), Some(eb)) = (face_at(all, a)?.exact, face_at(all, b)?.exact)
        && (crate::turn::chamfered([&ea, &eb]) || curved_shared(body, all, [a, b])?)
    {
        return crate::turn::exact_mitre(body, all, v, [a, b], reach, res, budget, stop);
    }
    // a cylinder and a torus on one plane support (row `BL54d`); where their side rails
    // leave apart, the torus cut by the cylinder's side face ([`crate::turn::exact_turn`])
    if matches!(
        (face_at(all, a)?.exact, face_at(all, b)?.exact),
        (Some(ExactRound::Cylinder(_)), Some(ExactRound::Torus(_)))
            | (Some(ExactRound::Torus(_)), Some(ExactRound::Cylinder(_)))
    ) {
        if let Ok([xa, xb]) = crate::turn::side_ends(all, [a, b])
            && !((xa - xb).length() <= reach)
        {
            return crate::turn::exact_mitre(body, all, v, [a, b], reach, res, budget, stop);
        }
        return crate::turn::plane_mitre(body, all, v, [a, b], reach, res, budget, stop);
    }
    let (ca, ua) = axis(face_at(all, a)?, a.2)?;
    let (cb, ub) = axis(face_at(all, b)?, b.2)?;
    let r = ca.radius().mm();
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let two = meet_two(
        vertex,
        [(ca.frame().origin(), ua), (cb.frame().origin(), ub)],
    )
    .ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
    let (m, gap) = (two.point, two.gap);
    if !(gap <= reach) {
        // two rounds of unequal radii on one plane support (row `PF933`): their axes pass
        // apart and they meet in a quartic, not an ellipse; the pin's mitre, the two
        // surfaces' intersection
        if shares_support(all, [a, b])? {
            return crate::turn::exact_mitre(body, all, v, [a, b], reach, res, budget, stop);
        }
        return Err(CornerError::AxesApart { gap });
    }
    // a turn so near straight that the meet's place along the axes is not certified within
    // the reach (row BL39): refused by name, never built with its ends apart
    if !(two.drift <= reach) {
        return Err(CornerError::NearStraight {
            sine: two.sine,
            drift: two.drift,
        });
    }
    let n = (ua - ub).normalized().ok_or(CornerError::Shape)?.as_vec();
    // trim the four rails; the two on the shared support must meet, and the other two
    // (or, where they end apart beside a sharp edge, the side face's turn, row `BL64a`)
    let mut points: Vec<(FaceId, Point3)> = Vec::with_capacity(4);
    for x in [a, b] {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        for rail in &mut f.rails {
            let p = trim_rail(body, &surface, rail, x.2, m, n, res, edge)?;
            points.push((rail.face, p));
        }
    }
    let [(fa0, pa0), (fa1, pa1), (fb0, pb0), (fb1, pb1)] = points.as_slice() else {
        return Err(CornerError::Faces);
    };
    // each face's side rail (the one off the shared support), by index
    let (shared, side, [ia, ib]) = if fa0 == fb0 || fa0 == fb1 {
        let other = if fa0 == fb0 { *pb0 } else { *pb1 };
        let rest = if fa0 == fb0 { *pb1 } else { *pb0 };
        ((*pa0, other), (*pa1, rest), [1, usize::from(fa0 == fb0)])
    } else if fa1 == fb0 || fa1 == fb1 {
        let other = if fa1 == fb0 { *pb0 } else { *pb1 };
        let rest = if fa1 == fb0 { *pb1 } else { *pb0 };
        ((*pa1, other), (*pa0, rest), [0, usize::from(fa1 == fb0)])
    } else {
        // no shared support: a crossed turn (row `PF35`), each rail meeting the other
        // round's across one of the corner's two other edges
        let pairs = if (*pa0 - *pb0).length() + (*pa1 - *pb1).length()
            <= (*pa0 - *pb1).length() + (*pa1 - *pb0).length()
        {
            [(*pa0, *pb0), (*pa1, *pb1)]
        } else {
            [(*pa0, *pb1), (*pa1, *pb0)]
        };
        for (p, q) in pairs {
            let gap = (p - q).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        let ellipse = plane_cut(m, n, ua, r)?;
        return ends_rounded(all, v, [a, b], &ellipse, pairs[0].0, pairs[1].0, res);
    };
    let gap = (shared.0 - shared.1).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    // the ellipse: centre m, semi-axis r / |u.n| along u's part in the plane, r across
    let ellipse = plane_cut(m, n, ua, r)?;
    let side_gap = (side.0 - side.1).length();
    if !(side_gap <= reach) {
        return side_turn(
            body,
            all,
            v,
            [a, b],
            [ia, ib],
            [(ca, ua), (cb, ub)],
            &ellipse,
            shared.0,
            side,
            side_gap,
            reach,
            res,
            budget,
            stop,
        );
    }
    ends_rounded(all, v, [a, b], &ellipse, shared.0, side.0, res)
}

/// Ends both rounds of a mitre at `v` on the one arc of `ellipse` from `p` to `q`, the
/// short way.
fn ends_rounded(
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    ends: [At; 2],
    ellipse: &PlaneCut,
    p: Point3,
    q: Point3,
    res: Resolution,
) -> Result<(), CornerError> {
    let over = ellipse.arc(p, q)?;
    let curve = Curve::Ellipse(ellipse.curve);
    for x in ends {
        let f = face_at(all, x)?;
        let rib = rib_on(f, &curve, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// The section of a cylinder of radius `r` and axis direction `u` (unit) by the plane
/// through `m` (on the axis) normal to `n`: the ellipse centred at `m`, semi-axis
/// `r / |u.n|` along `u`'s part in the plane and `r` across.
struct PlaneCut {
    curve: Ellipse,
    centre: Point3,
    j: Vec3,
    y: Vec3,
    semi: f64,
    r: f64,
}

fn plane_cut(m: Point3, n: Vec3, u: Vec3, r: f64) -> Result<PlaneCut, CornerError> {
    let j = (u - n * u.dot(n))
        .normalized()
        .ok_or(CornerError::Shape)?
        .as_vec();
    let semi = r / u.dot(n).abs();
    let frame = Frame::new(m, n, j).ok_or(CornerError::Shape)?;
    let curve = Ellipse::new(
        frame,
        Length::from_mm(semi),
        Length::from_mm(r),
        Sense::Forward,
    )
    .map_err(|_| CornerError::Shape)?;
    Ok(PlaneCut {
        curve,
        centre: m,
        j,
        y: frame.y().as_vec(),
        semi,
        r,
    })
}

impl PlaneCut {
    /// The angle of `p` on the ellipse.
    fn param(&self, p: Point3) -> f64 {
        let w = p - self.centre;
        fmath::atan2(w.dot(self.y) / self.r, w.dot(self.j) / self.semi)
    }

    /// The short arc from `p` to `q`.
    fn arc(&self, p: Point3, q: Point3) -> Result<Extent1d, CornerError> {
        short_arc(self.param(p), self.param(q)).ok_or(CornerError::Shape)
    }
}

/// A turn of two plane rounds (cylinders) whose side rails reach the sharp edge between
/// their side faces apart (row `BL64a`; the pin's `FilletXSideFace` corner edge,
/// `blend/fillet_corner/p2.rs` and `topology/end_smooth.rs`, its cut
/// `fillet_geom::calc_fillet_int_side_face`). The rounds meet in the mitre ellipse from
/// their shared support's crossing to the first side rail's end along it, the shallower
/// round's; the deeper round runs on past that point and is cut by the shallower one's side
/// face, from it to where the deeper round's own side rail meets that face. The shallower
/// round ends on the mitre alone; the deeper one on the mitre and the cut
/// ([`FaceEnd::SideCut`]), and the shallower one's side face takes the cut in the gap
/// between its rail's end and the sharp edge's new end.
///
/// A plane side face cuts the cylinder in an exact ellipse, certified as the mitre is; a
/// cylinder side face's cut is the pin's march of the two surfaces
/// ([`crate::rib_march`]), sampled and owed its certificate ([`Owed::SideFaceTurn`]).
///
/// # Errors
///
/// [`CornerError::Apart`] (`gap`, the side rails' ends at the mitre plane) where the side
/// face is neither a plane nor a cylinder, the deeper rail misses it, the cut's ends miss
/// the cut or the march finds no cut; [`CornerError::Shape`], [`CornerError::Trim`],
/// [`CornerError::Pcurve`], [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
fn side_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [ia, ib]: [usize; 2],
    axes: [(scx_surface::Cylinder, Vec3); 2],
    ellipse: &PlaneCut,
    crossing: Point3,
    (sa, sb): (Point3, Point3),
    gap: f64,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let apart = CornerError::Apart { gap };
    // the shallower round: its side end comes first along the mitre from the crossing
    let c0 = ellipse.param(crossing);
    let along = |p: Point3| short_arc(c0, ellipse.param(p)).map_or(f64::INFINITY, |x| x.length());
    let [ax, bx] = axes;
    let (deep, shallow, i_deep, i_shallow, adjust, (cyl, u)) = if along(sb) <= along(sa) {
        (a, b, ia, ib, sb, ax)
    } else {
        (b, a, ib, ia, sa, bx)
    };
    let face_s = face_at(all, shallow)?
        .rails
        .get(i_shallow)
        .map(|r| r.face)
        .ok_or(CornerError::Faces)?;
    let side = body
        .face(face_s)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    // the deeper round's side rail runs on to the shallower one's side face
    let f = face_at(all, deep)?;
    let (surface, edge) = (f.surface.clone(), f.edge);
    let rail = f.rails.get_mut(i_deep).ok_or(CornerError::Faces)?;
    let t = rail_meets(rail, deep.2, &side).ok_or(apart)?;
    let low = trim_rail_at(body, &surface, rail, deep.2, t, res, edge)?;
    let (cut_curve, cut_over, on_blend, on_face, sampled) = match &side {
        Surface::Plane(p) => {
            let (q, ns) = (p.frame().origin(), p.frame().z().as_vec());
            let along_axis = u.dot(ns);
            if !(along_axis.abs() > 1e-12) {
                return Err(apart);
            }
            let o = cyl.frame().origin();
            let centre = o + u * (ns.dot(q - o) / along_axis);
            let cut = plane_cut(centre, ns, u, cyl.radius().mm())?;
            for p in [adjust, low] {
                let on = (cut.curve.point(cut.param(p)) - p).length();
                if !(on <= reach) {
                    return Err(CornerError::Apart { gap: on });
                }
            }
            let over = cut.arc(adjust, low)?;
            let curve = Curve::Ellipse(cut.curve);
            let on_blend = pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?;
            let on_face = pcurve_of(&curve, &side, over, res).map_err(CornerError::Pcurve)?;
            (curve, over, on_blend, on_face, None)
        }
        Surface::Cylinder(_) => {
            let m = side_march(&surface, &side, [adjust, low], reach, res, budget, stop)?
                .ok_or(apart)?;
            let acc = Accuracy::new(Length::from_mm(m.gap)).unwrap_or(Accuracy::ZERO);
            let [on_blend, on_face] = m.on;
            let rec = Recorded {
                acc,
                basis: Basis::Sampled {
                    owed: Owed::SideFaceTurn,
                },
            };
            (m.curve, m.over, on_blend, on_face, Some(Arc::new(rec)))
        }
        _ => return Err(apart),
    };
    let mitre_over = ellipse.arc(crossing, adjust)?;
    let mitre = Curve::Ellipse(ellipse.curve);
    let f = face_at(all, shallow)?;
    let rib = rib_on(f, &mitre, mitre_over, res)?;
    if let Some(end) = f.ends.get_mut(shallow.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib,
        };
    }
    let f = face_at(all, deep)?;
    let shared = rib_on(f, &mitre, mitre_over, res)?;
    let cut = Rib {
        grown: None,
        curve: cut_curve,
        over: cut_over,
        on_blend,
        on_face: Some(on_face),
        sampled,
    };
    // the chain runs from rail 0's end: the cut first where rail 0 is the side rail
    let cut_first = i_deep == 0;
    if let Some(end) = f.ends.get_mut(deep.2) {
        *end = FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: face_s,
            ribs: Box::new([shared, cut]),
            cut_first,
            off: [None; 2],
        };
    }
    Ok(())
}

/// The spine parameter where line rail `rail` meets `side` (a plane or a cylinder), nearest
/// its end `k`.
pub(crate) fn rail_meets(rail: &FaceRail, k: usize, side: &Surface) -> Option<f64> {
    let Curve::Line(l) = &rail.curve else {
        return None;
    };
    let (lo, d) = (l.origin(), l.direction());
    let end = if k == 0 {
        rail.over.min()
    } else {
        rail.over.max()
    };
    match side {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            let along = n.dot(d);
            (along.abs() > 1e-12).then(|| n.dot(p.frame().origin() - lo) / along)
        }
        Surface::Cylinder(c) => {
            let z = c.frame().z().as_vec();
            let w = lo - c.frame().origin();
            let (w, d) = (w - z * z.dot(w), d - z * z.dot(d));
            let r = c.radius().mm();
            let (qa, qb, qc) = (d.dot(d), 2.0 * w.dot(d), w.dot(w) - r * r);
            let disc = qb * qb - 4.0 * qa * qc;
            if !(qa > 1e-24) || !(disc >= 0.0) {
                return None;
            }
            let root = disc.sqrt();
            let [t0, t1] = [(-qb - root) / (2.0 * qa), (-qb + root) / (2.0 * qa)];
            Some(if (t0 - end).abs() <= (t1 - end).abs() {
                t0
            } else {
                t1
            })
        }
        _ => None,
    }
}

/// The pin's march of the deeper round `blend` and the side face `side` from `ends[0]` to
/// `ends[1]` ([`crate::rib_march::between`]); `None` where it finds no cut.
pub(crate) fn side_march(
    blend: &Surface,
    side: &Surface,
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<crate::rib_march::Marched>, CornerError> {
    let origin = Point2::new(0.0, 0.0);
    let mut at = ends.map(|p| (p, [origin; 2]));
    for (q, uv) in &mut at {
        for (slot, s) in uv.iter_mut().zip([blend, side]) {
            *slot = match s.invert(*q, None, None, budget, stop) {
                Ok(i) => i.into_foot().at,
                Err(SurfaceError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(CornerError::Stopped),
                Err(_) => return Ok(None),
            };
        }
    }
    let tol = res.approx().mm();
    match crate::rib_march::between(blend, side, [None, None], at, tol, reach, budget, stop) {
        Ok(m) => Ok(Some(m)),
        Err(Miss::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(Miss::Stopped) => Err(CornerError::Stopped),
        Err(Miss::Declined) => Ok(None),
    }
}

/// The cut of cylinder `cyl` by plane `plane` (row `NP1`): a circle where the plane is
/// square to the axis (within `1e-12` in the cosine), else [`plane_cut`]'s ellipse; `None`
/// where the plane runs along the axis.
pub(crate) fn cylinder_cut(cyl: &scx_surface::Cylinder, plane: &Plane) -> Option<Curve> {
    let (q, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let (o, u) = (cyl.frame().origin(), cyl.frame().z().as_vec());
    let along = u.dot(n);
    if !(along.abs() > 1e-12) {
        return None;
    }
    let centre = o + u * (n.dot(q - o) / along);
    let r = cyl.radius().mm();
    if (along.abs() - 1.0).abs() <= 1e-12 {
        let frame = Frame::new(centre, n, cyl.frame().x().as_vec())?;
        let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
        return Some(Curve::Circle(circle));
    }
    plane_cut(centre, n, u, r)
        .ok()
        .map(|c| Curve::Ellipse(c.curve))
}

/// The plane of a chord's or a chamfer's face, as a point on it and its unit normal.
fn plane_of(f: &BlendFace) -> Option<(Point3, Vec3)> {
    match f.exact {
        Some(ExactRound::Plane(p)) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    }
}

/// Trims both rails of face end `x` at the plane through `q` normal to `n`, and gives their
/// new ends, by support.
fn trim_both(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    x: At,
    q: Point3,
    n: Vec3,
    res: Resolution,
) -> Result<[(FaceId, Point3); 2], CornerError> {
    let f = face_at(all, x)?;
    let (surface, edge) = (f.surface.clone(), f.edge);
    let [r0, r1] = &mut f.rails;
    let p0 = trim_rail(body, &surface, r0, x.2, q, n, res, edge)?;
    let p1 = trim_rail(body, &surface, r1, x.2, q, n, res, edge)?;
    Ok([(r0.face, p0), (r1.face, p1)])
}

/// The straight rib from `p` to `q`.
fn segment(p: Point3, q: Point3) -> Result<(Curve, Extent1d), CornerError> {
    let line = Line::through(p, q).map_err(|_| CornerError::Shape)?;
    let over = Extent1d::new(0.0, 1.0).ok_or(CornerError::Shape)?;
    Ok((Curve::Line(line), over))
}

/// Solves the mitre of two chords or chamfers at `v` (row `BL15`): each face's rails are
/// trimmed at the other's plane, and both end on the line the planes meet in, from their
/// rails' crossing on the shared support to the sharp edge, where [`classify`] found both
/// side rails arrive at one point.
fn chord_mitre(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [(qa, na), (qb, nb)]: [(Point3, Vec3); 2],
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let ends_a = trim_both(body, all, a, qb, nb, res)?;
    let ends_b = trim_both(body, all, b, qa, na, res)?;
    // pair the ends by support: one shared, and the two beside the sharp edge
    let mut shared = None;
    let mut side = Vec::with_capacity(2);
    for (f, p) in ends_a {
        match ends_b.iter().find(|(g, _)| *g == f) {
            Some((_, q)) => shared = Some((p, *q)),
            None => side.push(p),
        }
    }
    for (g, q) in ends_b {
        if !ends_a.iter().any(|(f, _)| *f == g) {
            side.push(q);
        }
    }
    let (Some(shared), [s0, s1]) = (shared, side.as_slice()) else {
        return Err(CornerError::Faces);
    };
    let gap = (shared.0 - shared.1).length();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    // side rails that reach the sharp edge apart: the side-face turn (row PT8)
    let side_gap = (*s0 - *s1).length();
    if !(side_gap <= reach) {
        let side_of = |ends: &[(FaceId, Point3); 2], other: &[(FaceId, Point3); 2]| {
            ends.iter()
                .position(|(f, _)| !other.iter().any(|(g, _)| g == f))
        };
        let (Some(ia), Some(ib)) = (side_of(&ends_a, &ends_b), side_of(&ends_b, &ends_a)) else {
            return Err(CornerError::Faces);
        };
        return chord_side_turn(
            body,
            all,
            v,
            [a, b],
            [ia, ib],
            shared.0,
            side_gap,
            reach,
            res,
        );
    }
    let (curve, over) = segment(shared.0, *s0)?;
    for x in [a, b] {
        let f = face_at(all, x)?;
        let rib = rib_on(f, &curve, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot: 0,
                rib,
            };
        }
    }
    Ok(())
}

/// Solves the side-face turn of two chords or chamfers at `v` whose side rails reach the
/// sharp edge apart (row `PT8`; the pin's `FilletXSideFace` edge, the plane case of
/// [`side_turn`]). Each face's rails are trimmed at the other's plane already, so both side
/// ends lie on the mitre line from the shared support's crossing `crossing`; the shallower
/// face's side end (`ia`/`ib` index each face's side rail) comes first along it. The
/// shallower face ends on the mitre from the crossing to its side end; the deeper face's
/// side rail runs on to the shallower one's side face (a plane), and the deeper face ends on
/// the mitre and then the line its plane cuts that side face in, from the shallower side end
/// to its own rail's new end ([`FaceEnd::SideCut`]). Plane meets plane in a line, so every
/// rib is exact.
///
/// # Errors
///
/// [`CornerError::Apart`] (`gap`, the side ends' distance) where the side face is not a
/// plane or the deeper rail misses it; [`CornerError::Shape`], [`CornerError::Trim`] and
/// [`CornerError::Pcurve`].
#[allow(clippy::too_many_arguments)]
fn chord_side_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    [ia, ib]: [usize; 2],
    crossing: Point3,
    gap: f64,
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let apart = CornerError::Apart { gap };
    let side_end =
        |all: &mut [Vec<BlendFace>], x: At, i: usize| -> Result<(FaceId, Point3), CornerError> {
            let f = face_at(all, x)?;
            let rail = f.rails.get(i).ok_or(CornerError::Faces)?;
            let t = if x.2 == 0 {
                rail.over.min()
            } else {
                rail.over.max()
            };
            Ok((rail.face, rail.curve.point(t)))
        };
    let (fa, pa) = side_end(all, a, ia)?;
    let (fb, pb) = side_end(all, b, ib)?;
    let (deep, shallow, i_deep, face_s, adjust) =
        if (pb - crossing).length() <= (pa - crossing).length() {
            (a, b, ia, fb, pb)
        } else {
            (b, a, ib, fa, pa)
        };
    let side = body
        .face(face_s)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    let Surface::Plane(side_plane) = &side else {
        return Err(apart);
    };
    let (qs, ns) = (side_plane.frame().origin(), side_plane.frame().z().as_vec());
    // the deeper face's side rail runs on to the shallower one's side face
    let f = face_at(all, deep)?;
    let (qd, nd) = plane_of(f).ok_or(CornerError::NotPlane { edge: f.edge })?;
    let (surface, edge) = (f.surface.clone(), f.edge);
    let rail = f.rails.get_mut(i_deep).ok_or(CornerError::Faces)?;
    let t = rail_meets(rail, deep.2, &side).ok_or(apart)?;
    let low = trim_rail_at(body, &surface, rail, deep.2, t, res, edge)?;
    // the cut: the deeper plane on the side face, from the shallower side end to `low`
    let (cut_curve, cut_over) = segment(adjust, low)?;
    let on_blend = pcurve_of(&cut_curve, &surface, cut_over, res).map_err(CornerError::Pcurve)?;
    let on_face = pcurve_of(&cut_curve, &side, cut_over, res).map_err(CornerError::Pcurve)?;
    // the cut's ends on both planes: the shallower side end on the deeper plane, and the
    // deeper rail's new end on the side face
    for ((q, n), p) in [((qd, nd), adjust), ((qs, ns), low), ((qs, ns), adjust)] {
        let off = n.dot(p - q).abs();
        if !(off <= reach) {
            return Err(CornerError::Apart { gap: off });
        }
    }
    let (mitre, mitre_over) = segment(crossing, adjust)?;
    let f = face_at(all, shallow)?;
    let rib = rib_on(f, &mitre, mitre_over, res)?;
    if let Some(end) = f.ends.get_mut(shallow.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot: 0,
            rib,
        };
    }
    let f = face_at(all, deep)?;
    let shared = rib_on(f, &mitre, mitre_over, res)?;
    let cut = Rib {
        grown: None,
        curve: cut_curve,
        over: cut_over,
        on_blend,
        on_face: Some(on_face),
        sampled: None,
    };
    // the chain runs from rail 0's end: the cut first where rail 0 is the side rail
    let cut_first = i_deep == 0;
    if let Some(end) = f.ends.get_mut(deep.2) {
        *end = FaceEnd::SideCut {
            vertex: v,
            slot: 0,
            face: face_s,
            ribs: Box::new([shared, cut]),
            cut_first,
            off: [None; 2],
        };
    }
    Ok(())
}

/// Solves the facet of three or more chords or chamfers at `v` (rows `BL15`, `BL22`,
/// [`ChamferCorner::Facet`]): on each support two chamfers' rails cross; the facet is the
/// plane through the crossings (on one plane within the reach, as [`classify`] found), and
/// each chamfer, trimmed there, ends on the straight rib between its two crossings, one side
/// of the facet's polygon.
pub(crate) fn facet(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<CornerFace, CornerError> {
    let at = ends_at(all, v);
    if at.len() < 3 {
        return Err(CornerError::Faces);
    }
    let mut planes = Vec::with_capacity(at.len());
    for &x in &at {
        let f = face_at(all, x)?;
        planes.push(plane_of(f).ok_or(CornerError::NotPlane { edge: f.edge })?);
    }
    // each support's crossing, where one chamfer's rail on it meets the other's plane; the
    // other's rail meets the first's plane there too, within the reach
    let mut rails: Vec<(FaceId, usize, Point3, Vec3)> = Vec::with_capacity(2 * at.len());
    for (k, &x) in at.iter().enumerate() {
        let f = face_at(all, x)?;
        for rail in &f.rails {
            let Curve::Line(l) = &rail.curve else {
                return Err(CornerError::Trim { edge: f.edge });
            };
            rails.push((rail.face, k, l.origin(), l.direction()));
        }
    }
    let hit = |o: Point3, d: Vec3, (q, n): (Point3, Vec3)| {
        let along = n.dot(d);
        (along.abs() > 1e-12).then(|| o + d * (n.dot(q - o) / along))
    };
    let mut cross: Vec<(FaceId, Point3)> = Vec::with_capacity(at.len());
    for (k, &(s, i, o, d)) in rails.iter().enumerate() {
        let Some(&(_, j, oj, dj)) = rails.iter().skip(k + 1).find(|r| r.0 == s) else {
            continue;
        };
        let (Some(&pi), Some(&pj)) = (planes.get(i), planes.get(j)) else {
            return Err(CornerError::Faces);
        };
        let (Some(x), Some(y)) = (hit(o, d, pj), hit(oj, dj, pi)) else {
            return Err(CornerError::Shape);
        };
        let gap = (x - y).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
        cross.push((s, x));
    }
    if cross.len() != at.len() {
        return Err(CornerError::Faces);
    }
    let points: Vec<Point3> = cross.iter().map(|(_, p)| *p).collect();
    let (x0, n, gap) = plane_through(&points).ok_or(CornerError::Shape)?;
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    let x1 = points
        .iter()
        .copied()
        .find(|p| (*p - x0).length() > reach)
        .ok_or(CornerError::Shape)?;
    let frame = Frame::new(x0, n, x1 - x0).ok_or(CornerError::Shape)?;
    let plane = Surface::Plane(Plane::new(frame));
    let at_support = |f: FaceId| {
        cross
            .iter()
            .find(|(g, _)| *g == f)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let mut ribs = Vec::with_capacity(at.len());
    for (slot, &x) in at.iter().enumerate() {
        let ends = trim_both(body, all, x, x0, n, res)?;
        let mut feet = [x0; 2];
        for (foot, (f, p)) in feet.iter_mut().zip(ends) {
            *foot = at_support(f)?;
            let gap = (p - *foot).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        let [f0, f1] = feet;
        let (curve, over) = segment(f0, f1)?;
        end_on(all, x, v, slot, &curve, over, &plane, res, &mut ribs)?;
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(CornerFace {
        vertex: v,
        surface: plane,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    })
}

/// Solves the mitre of three or more chamfers at `v` (row `BL22`, [`ChamferCorner::Mitre`]):
/// [`apex_ends`] from the faces' own planes and rails gives each its chain of ridges; each
/// rail is trimmed at the plane of the chamfer across its first ridge (the one sharing its
/// support), and each face ends on its chain ([`FaceEnd::Mitred`]), each ridge one straight
/// rib shared by its two faces, by slot. The faces' planes are the chamfers' own: no face is
/// added.
pub(crate) fn apex(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
) -> Result<(), CornerError> {
    let at = ends_at(all, v);
    let n = at.len();
    if n < 3 {
        return Err(CornerError::Faces);
    }
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let mut strips = Vec::with_capacity(n);
    let mut edges = Vec::with_capacity(n);
    for &x in &at {
        let f = face_at(all, x)?;
        let plane = plane_of(f).ok_or(CornerError::NotPlane { edge: f.edge })?;
        let (dir, _) = away(body, f.edge, v).map_err(|_| CornerError::Trim { edge: f.edge })?;
        let line = |r: &FaceRail| match &r.curve {
            Curve::Line(l) => Ok((r.face, l.origin())),
            _ => Err(CornerError::Trim { edge: f.edge }),
        };
        let [ra, rb] = &f.rails;
        let rails = [line(ra)?, line(rb)?];
        edges.push(f.edge);
        strips.push(Strip { dir, plane, rails });
    }
    let ends =
        mitre_ends(body, v, vertex, &strips, &edges, 0.0, reach).ok_or(CornerError::Shape)?;
    for (i, (&x, (chain, across))) in at.iter().zip(&ends.chains).enumerate() {
        // each rail ends on the plane of the chamfer across its end's ridge
        let (Some(&j0), Some(&j1), Some(&p0), Some(&p1)) =
            (across.first(), across.last(), chain.first(), chain.last())
        else {
            return Err(CornerError::Faces);
        };
        let (Some(c0), Some(c1)) = (strips.get(j0), strips.get(j1)) else {
            return Err(CornerError::Faces);
        };
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let e0 = trim_rail(body, &surface, r0, x.2, c0.plane.0, c0.plane.1, res, edge)?;
        let e1 = trim_rail(body, &surface, r1, x.2, c1.plane.0, c1.plane.1, res, edge)?;
        for (e, k) in [(e0, p0), (e1, p1)] {
            let q = ends.points.get(k).copied().ok_or(CornerError::Faces)?;
            let gap = (e - q).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        // each ridge one curve for both its faces: from its lower point to its higher
        let mut ribs = Vec::with_capacity(across.len());
        for (w, &j) in chain.windows(2).zip(across) {
            let &[a, b] = w else {
                return Err(CornerError::Faces);
            };
            let (lo, hi) = (a.min(b), a.max(b));
            let (Some(&p), Some(&q)) = (ends.points.get(lo), ends.points.get(hi)) else {
                return Err(CornerError::Faces);
            };
            let (curve, over) = segment(p, q)?;
            let slot = n + n * i.min(j) + i.max(j);
            ribs.push((slot, rib_on(f, &curve, over, res)?));
        }
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Mitred { vertex: v, ribs };
        }
    }
    Ok(())
}

/// Solves a ball at `v`: trims each of the three or more equal rounds at its section through
/// the point their axes meet, ends each on that section's arc, and gives the sphere they
/// meet on (four or more where [`classify`] found one ball touching every support, row
/// `BL29b`). Where three radii differ (a suitcase corner [`classify`] routed here, row
/// `BL13`), the torus instead ([`suitcase_ball`]); where four supports' inner planes meet
/// on one ridge, two spheres and the round along it ([`ridge_ball`], row `BL29c`): one
/// builder for all, read from the radii and the supports. Three rounds beside curved faces are
/// [`quadric_ball`]'s, and three beside a plane's tangent seam into a cylinder
/// [`support_ball`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn ball(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CornerFace>, CornerError> {
    if let Some(faces) = support_ball::solve(body, plan, asks, all, v, reach, res, budget, stop)? {
        return Ok(faces);
    }
    if let Some(face) = quadric_ball::solve(body, plan, asks, all, v, reach, res, budget, stop)? {
        return Ok(vec![face]);
    }
    let at = ends_at(all, v);
    let n = at.len();
    if n < 3 {
        return Err(CornerError::Faces);
    }
    let mut axes = Vec::with_capacity(n);
    for &x in &at {
        let (c, u) = axis(face_at(all, x)?, x.2)?;
        axes.push((c, u));
    }
    let r = axes.first().map_or(0.0, |(c, _)| c.radius().mm());
    let equal = axes
        .iter()
        .all(|(c, _)| (c.radius().mm() - r).abs() <= 1e-12 * r.abs().max(c.radius().mm()));
    if !equal {
        if n != 3 {
            return Err(CornerError::Faces);
        }
        // two equal rounds and a larger one: the suitcase corner classify routed here
        return Ok(vec![suitcase_ball(body, all, v, &at, &axes, reach, res)?]);
    }
    if n >= 4 {
        let point = body.vertex(v).ok_or(CornerError::Faces)?.point();
        let edges: Vec<EdgeId> = at
            .iter()
            .map(|&x| face_at(all, x).map(|f| f.edge))
            .collect::<Result<_, _>>()?;
        let floor = RIDGE * res.approx().mm();
        match shrunk_apex(body, v, point, &edges, r, floor) {
            Some(Apex::One) => {}
            Some(Apex::Ridge(ridge)) => {
                return ridge_ball(body, all, v, &at, &axes, &ridge, reach, res);
            }
            Some(Apex::Split) | None => return Err(CornerError::Faces),
        }
    }
    let lines: Vec<(Point3, Vec3)> = axes.iter().map(|(c, u)| (c.frame().origin(), *u)).collect();
    let (centre, gap) = meet(&lines).ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
    if !(gap <= reach) {
        return Err(CornerError::AxesApart { gap });
    }
    // trim each round's rails at its section through the centre
    let mut feet: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(n);
    for (&x, (_, u)) in at.iter().zip(&axes) {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let p0 = trim_rail(body, &surface, r0, x.2, centre, *u, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, centre, *u, res, edge)?;
        feet.push([(r0.face, p0), (r1.face, p1)]);
    }
    // each support's two rail ends are one foot
    let mut points: Vec<(FaceId, Point3)> = Vec::with_capacity(n);
    for &(face, p) in feet.iter().flatten() {
        match points.iter().find(|(g, _)| *g == face) {
            Some((_, q)) => {
                let gap = (p - *q).length();
                if !(gap <= reach) {
                    return Err(CornerError::Apart { gap });
                }
            }
            None => points.push((face, p)),
        }
    }
    if points.len() != n {
        return Err(CornerError::Faces);
    }
    let dirs: Vec<Vec3> = points.iter().map(|(_, p)| *p - centre).collect();
    let sphere = sphere_on(centre, r, &dirs)?;
    let mut ribs = Vec::with_capacity(n);
    for (slot, ((&x, (_, u)), pair)) in at.iter().zip(&axes).zip(&feet).enumerate() {
        let [(_, p), (_, q)] = *pair;
        let (curve, over) = arc(centre, *u, r, p, q)?;
        end_on(all, x, v, slot, &curve, over, &sphere, res, &mut ribs)?;
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(vec![CornerFace {
        vertex: v,
        surface: sphere,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    }])
}

/// Solves a corner of four equal rounds whose supports' inner planes meet on one ridge
/// (row `BL29c`; [`shrunk_apex`] found it): the shrunk solid's corner is that edge, so the rounded
/// corner is the sphere about each of its ends and the round about it, `r` from both
/// supports of `ridge.pair` (research 80 "`BL29c` as built").
///
/// Each ball's two rounds (those on its third support) are trimmed at their sections
/// through the point their axes meet, checked within `reach` of the ridge's end and to
/// leave one foot on the third support; each round ends on its section's arc on that
/// sphere. The ridge round's ends are its sections through the two centres, arcs between
/// the feet on the pair's supports, each shared by a sphere and the round; it meets each
/// support of the pair on the line between that support's two feet, each foot checked
/// within `reach` of its end's section of the round. Three faces: two spheres and a
/// cylinder.
#[allow(clippy::too_many_arguments)]
fn ridge_ball(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    axes: &[(scx_surface::Cylinder, Vec3)],
    ridge: &Ridge,
    reach: f64,
    res: Resolution,
) -> Result<Vec<CornerFace>, CornerError> {
    let n = at.len();
    let r = axes.first().map_or(0.0, |(c, _)| c.radius().mm());
    // the ball each round ends on: the one whose third support it rests on
    let mut side = Vec::with_capacity(n);
    for &x in at {
        let f = face_at(all, x)?;
        let faces = [f.rails[0].face, f.rails[1].face];
        let (k, third) = ridge
            .third
            .iter()
            .enumerate()
            .find(|(_, t)| faces.contains(t))
            .ok_or(CornerError::Faces)?;
        let other = faces.iter().find(|g| *g != third);
        if !other.is_some_and(|g| ridge.pair.contains(g)) {
            return Err(CornerError::Faces);
        }
        side.push(k);
    }
    // each ball's centre: where its two rounds' axes meet, by the ridge's end
    let mut centres = ridge.centres;
    for (k, centre) in centres.iter_mut().enumerate() {
        let lines: Vec<(Point3, Vec3)> = axes
            .iter()
            .zip(&side)
            .filter(|(_, s)| **s == k)
            .map(|((c, u), _)| (c.frame().origin(), *u))
            .collect();
        if lines.len() != 2 {
            return Err(CornerError::Faces);
        }
        let (c, gap) = meet(&lines).ok_or(CornerError::AxesApart { gap: f64::INFINITY })?;
        let gap = gap.max((c - *centre).length());
        if !(gap <= reach) {
            return Err(CornerError::AxesApart { gap });
        }
        *centre = c;
    }
    let [c0, c1] = centres;
    let u = (c1 - c0).normalized().ok_or(CornerError::Shape)?.as_vec();
    // trim each round at its section through its ball's centre
    let mut feet: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(n);
    for ((&x, (_, w)), &k) in at.iter().zip(axes).zip(&side) {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let c = centres.get(k).copied().ok_or(CornerError::Faces)?;
        let p0 = trim_rail(body, &surface, r0, x.2, c, *w, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, c, *w, res, edge)?;
        feet.push([(r0.face, p0), (r1.face, p1)]);
    }
    // each ball's foot on a support, one for both its rounds there
    let foot = |k: usize, g: FaceId| -> Result<Point3, CornerError> {
        let mut found: Option<Point3> = None;
        for (pair, _) in feet.iter().zip(&side).filter(|(_, s)| **s == k) {
            for &(h, p) in pair {
                if h != g {
                    continue;
                }
                if let Some(q) = found {
                    let gap = (p - q).length();
                    if !(gap <= reach) {
                        return Err(CornerError::Apart { gap });
                    }
                } else {
                    found = Some(p);
                }
            }
        }
        found.ok_or(CornerError::Faces)
    };
    let [fp, fq] = ridge.pair;
    let mut on_pair = Vec::with_capacity(2);
    let mut faces = Vec::with_capacity(3);
    let mut seams = Vec::with_capacity(2);
    for (k, (&centre, &third)) in centres.iter().zip(&ridge.third).enumerate() {
        let (p, q, t) = (foot(k, fp)?, foot(k, fq)?, foot(k, third)?);
        // the ridge round's end: both feet in its section through the centre, `r` from it
        for w in [p, q] {
            let d = w - centre;
            let gap = d.dot(u).abs().max((d.length() - r).abs());
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        on_pair.push([p, q]);
        let sphere = sphere_on(centre, r, &[p - centre, q - centre, t - centre])?;
        let mut ribs = Vec::with_capacity(3);
        for (slot, ((&x, (_, w)), pair)) in at.iter().zip(axes).zip(&feet).enumerate() {
            if side.get(slot) != Some(&k) {
                continue;
            }
            let [(_, a), (_, b)] = *pair;
            let (curve, over) = arc(centre, *w, r, a, b)?;
            end_on(all, x, v, slot, &curve, over, &sphere, res, &mut ribs)?;
        }
        let (curve, over) = arc(centre, u, r, p, q)?;
        ribs.push((
            n + k,
            pcurve_of(&curve, &sphere, over, res).map_err(CornerError::Pcurve)?,
        ));
        seams.push(Seam {
            slot: n + k,
            curve,
            over,
        });
        let like = at
            .iter()
            .zip(&side)
            .find(|(_, s)| **s == k)
            .map(|(x, _)| *x)
            .ok_or(CornerError::Faces)?;
        faces.push(CornerFace {
            vertex: v,
            surface: sphere,
            ribs,
            like,
            sides: SidesFrom::Rib,
            contacts: Vec::new(),
            seams: Vec::new(),
            pole: false,
        });
    }
    // the ridge round: about the line through the centres, its seam opposite the patch
    let [[p0, q0], [p1, q1]] = *on_pair.as_slice() else {
        return Err(CornerError::Faces);
    };
    let mid = (p0 - c0) + (q0 - c0);
    let frame = Frame::new(c0, u, -mid).ok_or(CornerError::Shape)?;
    let round = Surface::Cylinder(
        scx_surface::Cylinder::new(frame, Length::from_mm(r), Sense::Forward)
            .map_err(|_| CornerError::Shape)?,
    );
    let mut ribs = Vec::with_capacity(2);
    for s in &seams {
        ribs.push((
            s.slot,
            pcurve_of(&s.curve, &round, s.over, res).map_err(CornerError::Pcurve)?,
        ));
    }
    let mut contacts = Vec::with_capacity(2);
    for (g, a, b) in [(fp, p0, p1), (fq, q0, q1)] {
        let (curve, over) = segment(a, b)?;
        let support = body.face(g).ok_or(CornerError::Faces)?.surface();
        contacts.push(Contact {
            face: g,
            on_corner: pcurve_of(&curve, &round, over, res).map_err(CornerError::Pcurve)?,
            on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
            curve,
            over,
        });
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    faces.push(CornerFace {
        vertex: v,
        surface: round,
        ribs,
        like,
        sides: SidesFrom::Contact,
        contacts,
        seams,
        pole: false,
    });
    Ok(faces)
}

/// The sphere of radius `r` about `centre` whose patch's feet lie along `dirs` from it: the
/// seam opposite the feet, the poles a quarter turn from their middle, the direction as far
/// from every foot (the least-squares solution of `w · d = r²`, exact for three feet). The
/// patch is the feet's spherical polygon (a convex vertex's normals), inside the hemisphere
/// about that middle wherever the feet are. `Wide` where they span a hemisphere.
fn sphere_on(centre: Point3, r: f64, dirs: &[Vec3]) -> Result<Surface, CornerError> {
    // (sum w w^T) d = r² sum w, symmetric: its columns are its rows
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mut c0, mut c1, mut c2, mut rhs) = (zero, zero, zero, zero);
    for w in dirs {
        c0 += *w * w.x;
        c1 += *w * w.y;
        c2 += *w * w.z;
        rhs += *w * (r * r);
    }
    let d = solve3([c0, c1, c2], rhs)
        .and_then(Vec3::normalized)
        .ok_or(CornerError::Wide)?
        .as_vec();
    if !dirs.iter().all(|w| w.dot(d) > 1e-9 * r) {
        return Err(CornerError::Wide);
    }
    let first = dirs.first().copied().ok_or(CornerError::Faces)?;
    let frame = Frame::new(centre, d.cross(first), -d).ok_or(CornerError::Shape)?;
    Ok(Surface::Sphere(
        Sphere::new(frame, Length::from_mm(r), Sense::Forward).map_err(|_| CornerError::Shape)?,
    ))
}

/// The circle about `axis` through `centre` from `p` to `q` (both at `radius`), the short way
/// round (under a half turn), and its arc.
pub(crate) fn arc(
    centre: Point3,
    axis: Vec3,
    radius: f64,
    p: Point3,
    q: Point3,
) -> Result<(Curve, Extent1d), CornerError> {
    let (wp, wq) = (p - centre, q - centre);
    let z = if axis.dot(wp.cross(wq)) >= 0.0 {
        axis
    } else {
        -axis
    };
    let frame = Frame::new(centre, z, wp).ok_or(CornerError::Shape)?;
    let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)
        .map_err(|_| CornerError::Shape)?;
    let y = frame.y().as_vec();
    let x_axis = frame.x().as_vec();
    let angle = fmath::atan2(wq.dot(y), wq.dot(x_axis));
    let over = Extent1d::new(0.0, angle)
        .filter(|o| o.length() > 0.0 && angle < core::f64::consts::PI)
        .ok_or(CornerError::Shape)?;
    Ok((Curve::Circle(circle), over))
}

/// Ends face end `x` on rib `curve` over `over` at `slot`, and adds the rib's pcurve on the
/// corner's `surface` to `ribs`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn end_on(
    all: &mut [Vec<BlendFace>],
    x: At,
    v: VertexId,
    slot: usize,
    curve: &Curve,
    over: Extent1d,
    surface: &Surface,
    res: Resolution,
    ribs: &mut Vec<(usize, Curve2)>,
) -> Result<(), CornerError> {
    let on_corner = pcurve_of(curve, surface, over, res).map_err(CornerError::Pcurve)?;
    ribs.push((slot, on_corner));
    let f = face_at(all, x)?;
    let rib = rib_on(f, curve, over, res)?;
    if let Some(end) = f.ends.get_mut(x.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot,
            rib,
        };
    }
    Ok(())
}

/// Solves a suitcase corner at `v` (row `BL13`; [`suitcase`] routed it): the large round `R`
/// is trimmed at its section through the torus's centre, where its axis meets the plane of
/// the small axes, and each small round `r` at its section through its axis's foot from the
/// large axis, `R - r` from the centre. The torus (major `R - r`, minor `r`, a horn torus at
/// `R = 2 r`) meets the large round on its outer equator, each small round on a meridian,
/// and the small rounds' shared face on its top circle, a new edge there.
fn suitcase_ball(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    at: &[At],
    axes: &[(scx_surface::Cylinder, Vec3)],
    reach: f64,
    res: Resolution,
) -> Result<CornerFace, CornerError> {
    let radius = |k: usize| axes.get(k).map_or(0.0, |(c, _)| c.radius().mm());
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    let (big, small) = if same(radius(0), radius(1)) {
        (2, [0, 1])
    } else if same(radius(0), radius(2)) {
        (1, [0, 2])
    } else {
        (0, [1, 2])
    };
    let (big_r, r) = (radius(big), radius(small[0]));
    let m = big_r - r;
    let (cb, ub) = axes.get(big).ok_or(CornerError::Faces)?;
    let ob = cb.frame().origin();
    // the centre: the large axis meets the plane of the small axes (square to it)
    let (c0, _) = axes.get(small[0]).ok_or(CornerError::Faces)?;
    let centre = ob + *ub * ub.dot(c0.frame().origin() - ob);
    // each small axis's foot from the large axis, R - r out in that plane
    let mut feet_axis = [centre; 2];
    for (foot, &k) in feet_axis.iter_mut().zip(&small) {
        let (c, u) = axes.get(k).ok_or(CornerError::Faces)?;
        let o = c.frame().origin();
        let f = o + *u * u.dot(centre - o);
        let w = f - centre;
        let gap = w.dot(*ub).abs().max((w.length() - m).abs());
        if !(gap <= reach) {
            return Err(CornerError::AxesApart { gap });
        }
        *foot = f;
    }
    // trim: the large round at the centre's section, each small one at its foot's
    let mut ends: Vec<[(FaceId, Point3); 2]> = Vec::with_capacity(3);
    for (k, (&x, (_, u))) in at.iter().zip(axes).enumerate() {
        let q = match small.iter().position(|&s| s == k) {
            Some(i) => feet_axis.get(i).copied().ok_or(CornerError::Faces)?,
            None => centre,
        };
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let p0 = trim_rail(body, &surface, r0, x.2, q, *u, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, q, *u, res, edge)?;
        ends.push([(r0.face, p0), (r1.face, p1)]);
    }
    let get = |k: usize| ends.get(k).copied().ok_or(CornerError::Faces);
    let (eb, e0, e1) = (get(big)?, get(small[0])?, get(small[1])?);
    // the shared face of the small rounds, and each one's foot there
    let top = e0
        .iter()
        .map(|(g, _)| *g)
        .find(|g| e1.iter().any(|(h, _)| h == g))
        .ok_or(CornerError::Faces)?;
    let on = |e: [(FaceId, Point3); 2], g: FaceId| {
        e.iter()
            .find(|(h, _)| *h == g)
            .map(|(_, p)| *p)
            .ok_or(CornerError::Faces)
    };
    let off = |e: [(FaceId, Point3); 2]| {
        e.iter()
            .find(|(h, _)| *h != top)
            .copied()
            .ok_or(CornerError::Faces)
    };
    let (t0, t1) = (on(e0, top)?, on(e1, top)?);
    // each small round's other foot is the large round's on that face
    for e in [e0, e1] {
        let (g, p) = off(e)?;
        let gap = (p - on(eb, g)?).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    // the torus: z along the large axis toward the corner, the seam opposite the patch
    let mid = (feet_axis[0] - centre) + (feet_axis[1] - centre);
    let frame = Frame::new(centre, *ub, -mid).ok_or(CornerError::Shape)?;
    let torus = if same(m, r) {
        scx_surface::Torus::horn(frame, Length::from_mm(r), Sense::Forward)
    } else {
        scx_surface::Torus::new(
            frame,
            Length::from_mm(m),
            Length::from_mm(r),
            Sense::Forward,
        )
    }
    .map_err(|_| CornerError::Shape)?;
    let surface = Surface::Torus(torus);
    let mut ribs = Vec::with_capacity(3);
    for (k, &x) in at.iter().enumerate() {
        let (_, u) = axes.get(k).ok_or(CornerError::Faces)?;
        let [(_, p), (_, q)] = get(k)?;
        let (curve, over) = match small.iter().position(|&s| s == k) {
            Some(i) => arc(
                feet_axis.get(i).copied().ok_or(CornerError::Faces)?,
                *u,
                r,
                p,
                q,
            )?,
            None => arc(centre, *u, big_r, p, q)?,
        };
        end_on(all, x, v, k, &curve, over, &surface, res, &mut ribs)?;
    }
    // the top circle, R - r about the large axis on the shared face
    let support = body.face(top).ok_or(CornerError::Faces)?.surface();
    let lift = t0 - feet_axis[0];
    let (curve, over) = arc(centre + lift, *ub, m, t0, t1)?;
    let contact = Contact {
        face: top,
        on_corner: pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
        curve,
        over,
    };
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(CornerFace {
        vertex: v,
        surface,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: vec![contact],
        seams: Vec::new(),
        pole: false,
    })
}

/// Solves a setback corner at `v` (row `BL14d`) on its `hole`: each round's rails trimmed at
/// its section's plane (through the ball's centre, square to the edge), each rail end checked
/// against the section's end on its face within `reach`, and the face's end at `v` the
/// section arc as rib `slot` `i` (section `i`'s round). Gives each section's face end, in
/// the hole's loop order.
pub(crate) fn setback(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    hole: &crate::SetbackHole,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<At>, CornerError> {
    let at = ends_at(all, v);
    if at.len() != hole.sections.len() {
        return Err(CornerError::Faces);
    }
    let mut out = Vec::with_capacity(at.len());
    for (slot, section) in hole.sections.iter().enumerate() {
        let x = *at
            .iter()
            .find(|x| {
                all.get(x.0)
                    .and_then(|f| f.get(x.1))
                    .is_some_and(|f| f.edge == section.edge)
            })
            .ok_or(CornerError::Faces)?;
        let (q, n) = section.plane();
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.edge);
        let net = f.exact.is_none();
        for r in &mut f.rails {
            let want = section
                .faces
                .iter()
                .zip(section.ends)
                .find_map(|(g, e)| (*g == r.face).then_some(e))
                .ok_or(CornerError::Faces)?;
            // a net round's rail (a Gⁿ section's, row PT12) at its foot of the section's end
            let p = if net {
                crate::turn::trim_net_to(body, r, x.2, want, reach, res, edge, budget, stop)?
            } else {
                trim_rail(body, &surface, r, x.2, q, n, res, edge)?
            };
            let gap = (p - want).length();
            if !(gap <= reach) {
                return Err(CornerError::Apart { gap });
            }
        }
        let rib = if net {
            crate::turn::rib_on_net(f, &section.curve, section.over, res, budget, stop)?
        } else {
            rib_on(f, &section.curve, section.over, res)?
        };
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib,
            };
        }
        out.push(x);
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod spokes {
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    const R: f64 = 10.0;

    /// The frame at `o` whose normal leans off z by `tilt` towards x.
    fn frame(o: Point3, tilt: f64) -> Frame {
        let z = Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt));
        Frame::new(o, z, Vec3::new(0.0, 1.0, 0.0)).unwrap()
    }

    fn cylinder(tilt: f64) -> Surface {
        let c = Cylinder::new(
            frame(Point3::ORIGIN, tilt),
            Length::from_mm(R),
            Sense::Forward,
        );
        Surface::Cylinder(c.unwrap())
    }

    fn res() -> Resolution {
        Resolution::DEFAULT
    }

    fn holds(plane: &Surface, support: &Surface, point: Point3, foot: Point3) -> bool {
        spoke_holds(plane, point, SpokeKind::Lean, support, foot, res())
    }

    /// A line on a plane: its far end stands `h` off it, within the approximation tolerance and
    /// past it by a part in a thousand.
    #[test]
    fn a_line_is_held_to_a_plane_within_the_approximation_tolerance() {
        let support = Surface::Plane(Plane::new(frame(Point3::ORIGIN, 0.0)));
        let cut = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap(),
        ));
        for (h, on) in [(0.0, true), (0.999, true), (1.001, false)] {
            let foot = Point3::new(0.0, 3.0, h * res().approx().mm());
            assert_eq!(holds(&cut, &support, Point3::ORIGIN, foot), on, "{h}");
        }
    }

    /// A ruling is held, and a line that drifts off it by up to the approximation tolerance at
    /// its far end, short or long. Past that it is refused, though a short one is near the
    /// cylinder: no edge on the cylinder has such a line.
    #[test]
    fn a_line_on_a_cylinder_is_held_along_a_ruling_only() {
        let support = cylinder(0.0);
        // a plane through the axis
        let axial = Surface::Plane(Plane::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ));
        let at = |angle: f64, z: f64| Point3::new(R * fmath::cos(angle), R * fmath::sin(angle), z);
        let drift = res().approx().mm() / R;
        for z in [1.0, 40.0] {
            assert!(holds(&axial, &support, at(0.0, 0.0), at(0.0, z)));
            assert!(holds(&axial, &support, at(0.0, 0.0), at(0.9 * drift, z)));
            assert!(!holds(&axial, &support, at(0.0, 0.0), at(1.1 * drift, z)));
        }
        assert!(!holds(&axial, &support, at(0.0, 0.0), at(0.5, 0.0)));
    }

    /// The arc where a plane cuts a cylinder square is held, and the ellipse where it cuts it
    /// at a slant (row `PF973`), from rounding off square to well off it. A foot off that
    /// ellipse by twice the approximation tolerance is not.
    #[test]
    fn a_square_or_slanted_cut_is_held_and_a_foot_off_it_is_not() {
        let cut = Surface::Plane(Plane::new(frame(Point3::ORIGIN, 0.0)));
        let off = 2.0 * res().approx().mm();
        for tilt in [0.0, 0.9 * FLUSH, 1.1 * FLUSH, 1e-3, 0.3, -0.3] {
            // the plane z = 0 cuts the cylinder where x cos(tilt) and y lie on the circle of R
            let on = |angle: f64, out: f64| {
                Point3::new(
                    (R + out) * fmath::cos(angle) / fmath::cos(tilt),
                    (R + out) * fmath::sin(angle),
                    0.0,
                )
            };
            let support = cylinder(tilt);
            assert!(holds(&cut, &support, on(0.0, 0.0), on(0.5, 0.0)), "{tilt}");
            assert!(holds(&cut, &support, on(0.5, 0.0), on(-1.0, 0.0)), "{tilt}");
            assert!(!holds(&cut, &support, on(0.0, 0.0), on(0.5, off)), "{tilt}");
        }
    }

    /// A plane cuts a sphere in a circle (row `PF974`): the arc of a great circle and of a
    /// small one is held, a foot off the small one by twice the approximation tolerance is
    /// not.
    #[test]
    fn a_planes_cut_of_a_sphere_is_held_and_a_foot_off_it_is_not() {
        let s = Surface::Sphere(
            Sphere::new(
                frame(Point3::ORIGIN, 0.0),
                Length::from_mm(R),
                Sense::Forward,
            )
            .unwrap(),
        );
        let off = 2.0 * res().approx().mm();
        for h in [0.0, 0.6 * R, -0.3 * R] {
            let cut = Surface::Plane(Plane::new(frame(Point3::new(0.0, 0.0, h), 0.0)));
            let rho = (R * R - h * h).sqrt();
            let on = |angle: f64, out: f64| {
                Point3::new(
                    (rho + out) * fmath::cos(angle),
                    (rho + out) * fmath::sin(angle),
                    h,
                )
            };
            assert!(holds(&cut, &s, on(0.0, 0.0), on(0.3, 0.0)), "{h}");
            assert!(holds(&cut, &s, on(1.0, 0.0), on(-0.5, 0.0)), "{h}");
            assert!(!holds(&cut, &s, on(0.0, 0.0), on(0.3, off)), "{h}");
        }
    }
}
