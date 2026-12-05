// Written for solidcorex. Apache-2.0.
//! The Setback's G1 fill (row `BL14b`; research 80 §5.6, step 6c): the hole a setback
//! corner leaves ([`setback_hole`]) filled by an n-sided patch made tangent to the rounds and
//! faces it meets, with the certificate of that tangency along every side.
//!
//! **Between planes: the graph fill.** At a corner of three or more circular rounds between
//! planes, every spring a parabola, the fill is the pin's (`blend_setback/graph.rs`,
//! [`crate::planar_fill::graph`]): `2n` patches, a graph over the corner's axis, G1 to the
//! rounds, the faces and itself by construction, its heights the least bending energy that
//! the sector rows allow, certified to bend one way. Where it is not certified at the rule's
//! setbacks they grow to the least scale whose fill is (the pin's `make_setback_topology`
//! with `certified_scale`): the pass's fill is grown, [`setback_fill`] itself is not.
//!
//! **The fill elsewhere.** The hole's `2n` curves go to scx-make's [`n_sided_tangent`] in their loop
//! order, each section with its round's cylinder (the ball's centre on its axis, the axis the
//! section plane's normal) as its neighbour and each spring with its face's plane. The spring
//! is passed as the quadratic Bezier `P, X, Q` it is (its rail ends and the rails' crossing),
//! exact: the parabola has no NURBS form in scx-make, and the Bezier's middle, where the
//! fill splits each side, is the base point. Where a section meets a spring both run along
//! the round's rail (the section's tangent lies in the face, the spring's along the rail),
//! so each patch's corner derivatives are tangent to both neighbours there.
//!
//! **A chord (row `BL14g`).** A chamfer's section is its chord, with the chamfer's plane as
//! its neighbour. At the chord's ends the chamfer and the face meet at an angle, so no
//! tangent plane is tangent to both: the patch takes the chamfer's there (its corner
//! derivatives run along the chord and the rail), and each spring beside the chord turns
//! from it to its face. The fill is G0 at those corners, as across a turn's sharp edge
//! (row `BL14f`), and [`SetbackFill::is_g1`] says no.
//!
//! **The certificate.** Each side's tangency is the bound of the angle between the patch's
//! normal and the neighbour's closed-form normal at the patch's own point, from Bernstein
//! coefficients over whole spans, halved where needed ([`OuterJoin`]); the inner sides' as
//! `MK11g`'s. [`SetbackFill::is_g1`] holds only where every side, outer and inner, is proved
//! within [`G1_ANGLE`](scx_make::G1_ANGLE): nothing sampled is passed.
//!
//! **The scale.** [`g1_scale`] is `BL14a`'s [`search_scale`] with the fill's G1 as its
//! predicate, unchanged: G1 is not proved monotone in the scale, so it says
//! [`Monotone::unproven`], and the answer is claimed least only where the grid's first scale
//! holds.
//!
//! **G2 at a turn or a join (row `BL14c`, step 6d).** [`setback_fill_g2`] fills the hole of
//! rounds of a Gⁿ section (and circular ones) between planes where a sharp edge meets the
//! vertex or two rounds meet there: a corner of three or more rounds and nothing else is the
//! order-2 fill's ([`planar_fill`], PF911) or refused (PF1005). Each Gⁿ round's side is its
//! blend's own section at the setback ([`Blend::section_at`] at the station there, the same
//! ball's feet as the circle's), with the sweep of that section along the edge as its
//! neighbour ([`Neighbour::Sweep`]): between planes along a line the round is that sweep. The
//! patch is made for G2 ([`n_sided_curvature`]) and tangent as the G1 fill's is. A Gⁿ section
//! needs an exact fit (62 F16; [`NetError::ContactNeedsExact`] before any work).
//!
//! **Gⁿ rounds the fills do not take (PF1005).** The pin sets back a corner beside a face
//! that is not a plane only where its rounds are circular, filled G1
//! (`blend_corner::setback::classify_setback`, smlib#85); a corner of Gⁿ rounds there is no
//! Setback, and it builds none ([`FillError::BelowG2`]). At a corner of three or more rounds
//! and nothing else, it sets back only rounds of one kind, each of one radius: a circle among
//! Gⁿ rounds ([`FillError::UnlikeSections`]) or a law ([`HoleError::NotCircle`]) is refused,
//! decided from the asks and the faces before any work.

use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_make::{
    Neighbour, OuterJoin, PatchError, PatchSide, TangentFaces, n_sided_curvature, n_sided_tangent,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;
use scx_surface::blend::{
    Blend, NetError, NetFit, Section, SectionMemo, Side, Size as BallSize, StationCache, Support,
};
use scx_surface::certificate::SpanBound;

use crate::corner::curved::certify::{CurvedFillWhy, certify};
use crate::corner::curved::curved_setbacks;
use crate::corner::{BlendOptions, ask_of, room, smooth_planar};
use crate::planar_fill::graph::graph_fill;
use crate::planar_fill::{
    FacePlane, FillSheet, FillSide, HomNet, PlanarFillRefusal, Work, certify, clear_of_faces,
    planar_fill, sheet,
};
use crate::runout::outward;
use crate::setback::{
    CurvedFace, HoleError, HoleSection, Monotone, ScaleFound, ScaleGrid, ScaleSearch, SectionForm,
    SetbackHole, Spring, SpringForm, hole, scaled_options, search_scale, setback_hole,
};
use crate::{BlendAsk, Corner, Plan};

/// A setback corner's hole and its G1 fill ([`setback_fill`]).
#[derive(Debug, Clone)]
pub struct SetbackFill {
    /// The hole.
    pub hole: SetbackHole,
    /// The fill, a sheet of its faces.
    pub sheet: Brep,
    /// How it was made, with its faces.
    pub made: FillMade,
}

/// How a [`SetbackFill`] was made.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum FillMade {
    /// The graph fill of circular rounds between planes (`planar_fill/graph.rs`): `2n`
    /// faces, G1 to its rounds, its faces and itself by construction, certified to bend one
    /// way.
    Graph(GraphMade),
    /// The n-sided patch tangent to its neighbours, one face a side of the hole: side `2i`
    /// is section `i`, side `2i + 1` spring `i`, with its certificates.
    Tangent(TangentFaces),
}

/// The graph fill's faces ([`FillMade::Graph`]).
#[derive(Debug, Clone, PartialEq)]
pub struct GraphMade {
    /// The faces: the setback patches in the hole's order, then the interior parts.
    pub faces: Vec<FaceId>,
    /// For each side of the hole (side `2i` section `i`, side `2i + 1` spring `i`) its edges
    /// in the sheet, in the loop's order.
    pub rims: Vec<Vec<EdgeId>>,
    /// The degree of the height over the corner's axis.
    pub degree: usize,
}

impl SetbackFill {
    /// Whether the fill is G1 at every side, to the rounds and faces and between its own
    /// faces: the graph fill by construction, the n-sided patch where every side, outer and
    /// inner, is proved.
    #[must_use]
    pub fn is_g1(&self) -> bool {
        match &self.made {
            FillMade::Graph(_) => true,
            FillMade::Tangent(t) => t.is_g1(),
        }
    }

    /// The fill's faces.
    #[must_use]
    pub fn faces(&self) -> &[FaceId] {
        match &self.made {
            FillMade::Graph(g) => &g.faces,
            FillMade::Tangent(t) => &t.fill.faces,
        }
    }

    /// The n-sided patch's certificate along section `i`'s side, against its round; none for
    /// the graph fill.
    #[must_use]
    pub fn section_join(&self, i: usize) -> Option<&OuterJoin> {
        match &self.made {
            FillMade::Tangent(t) => t.outer.get(2 * i),
            FillMade::Graph(_) => None,
        }
    }

    /// The n-sided patch's certificate along spring `i`'s side, against its face; none for
    /// the graph fill.
    #[must_use]
    pub fn spring_join(&self, i: usize) -> Option<&OuterJoin> {
        match &self.made {
            FillMade::Tangent(t) => t.outer.get(2 * i + 1),
            FillMade::Graph(_) => None,
        }
    }
}

/// Why [`setback_fill`] gives no fill.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FillError {
    /// The corner leaves no hole ([`setback_hole`]).
    Hole(HoleError),
    /// A spring's face is not a plane (the hole is built only between plane faces, so the
    /// constructor's own fault).
    NotPlane {
        /// The face.
        face: FaceId,
    },
    /// The patch was not made ([`n_sided_tangent`]).
    Patch(PatchError),
    /// A Gⁿ round's section at the setback was not made, or a Gⁿ section was asked with a
    /// fit other than exact ([`NetError::ContactNeedsExact`], 62 F16).
    Net {
        /// The round's edge.
        edge: EdgeId,
        /// Why.
        cause: NetError,
    },
    /// A round of a Gⁿ section beside a face that is not a plane: the pin sets back only
    /// circular rounds there, filled G1 (`classify_setback`, smlib#85; PF1005).
    BelowG2 {
        /// The face.
        face: FaceId,
    },
    /// A circular round among rounds of a Gⁿ section at a corner of three or more rounds and
    /// nothing else: the pin sets back only rounds of one kind there unless a setback is asked,
    /// and fills an asked one G1 from the Gⁿ round's own derivatives, which is not ported
    /// (`classify_setback`, `fill_hole_with` at order 1; PF1005).
    UnlikeSections {
        /// The circular round's edge.
        edge: EdgeId,
    },
    /// No order-2 fill is made between planes.
    Planar(PlanarFillRefusal),
    /// The fill beside a curved face is not certified (#2343).
    Curved(CurvedFillWhy),
}

impl FillError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Hole(e) => e.kind(),
            Self::NotPlane { .. } => ErrorKind::Defect,
            Self::Patch(e) => e.kind(),
            Self::Net { cause, .. } => cause.kind(),
            Self::Planar(_) | Self::Curved(_) => ErrorKind::Refused,
            Self::BelowG2 { .. } | Self::UnlikeSections { .. } => ErrorKind::Unsupported,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Hole(_) => "setback_fill_hole",
            Self::NotPlane { .. } => "setback_fill_not_plane",
            Self::Patch(e) => e.name(),
            Self::Net { cause, .. } => cause.name(),
            Self::BelowG2 { .. } => "setback_fill_below_g2",
            Self::UnlikeSections { .. } => "setback_fill_unlike_sections",
            Self::Planar(why) => why.name(),
            Self::Curved(why) => why.name(),
        }
    }
}

impl core::fmt::Display for FillError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Hole(e) => write!(f, "setback fill: {e}"),
            Self::NotPlane { .. } => write!(f, "setback fill: the face is not a plane"),
            Self::Patch(e) => write!(f, "setback fill: {e}"),
            Self::Net { cause, .. } => {
                write!(f, "setback fill: the round along the edge: {cause}")
            }
            Self::BelowG2 { .. } => write!(
                f,
                "setback fill: a Gⁿ round beside a face that is not a plane is not set back"
            ),
            Self::UnlikeSections { .. } => write!(
                f,
                "setback fill: a circular round among Gⁿ rounds is not set back"
            ),
            Self::Planar(why) => write!(f, "setback fill: {why}"),
            Self::Curved(why) => write!(f, "setback fill beside a curved face: {why}"),
        }
    }
}

impl core::error::Error for FillError {}

impl From<HoleError> for FillError {
    fn from(e: HoleError) -> Self {
        Self::Hole(e)
    }
}

impl From<PatchError> for FillError {
    fn from(e: PatchError) -> Self {
        Self::Patch(e)
    }
}

/// The hole at `corner` under `opts` ([`setback_hole`]) filled G1 to its rounds and faces
/// (module docs), in `body`'s resolution: at a corner of three or more circular rounds between
/// planes, each spring a parabola, the graph fill (`planar_fill/graph.rs`, the pin's
/// `graph_g1`); else the n-sided patch. Each degree tried and each certificate piece is one
/// unit of `budget` and polls `stop`.
///
/// # Errors
///
/// [`FillError::Hole`] as [`setback_hole`]; [`FillError::Planar`] where the graph fill is
/// refused; [`FillError::Patch`] as [`n_sided_tangent`]; [`FillError::NotPlane`] where a
/// spring's face is not a plane.
pub fn setback_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackFill, FillError> {
    let hole = setback_hole(body, plan, asks, corner, opts)?;
    if let Some(sides) = graph_sides(body, &hole) {
        let tolerance = body.resolution().approx().mm();
        let fill = graph_fill(&sides, tolerance, &mut Work { budget, stop })?;
        let doc = Document::with_resolution(body.resolution());
        let FillSheet {
            body: sheet_body,
            faces,
            rims,
        } = sheet(&fill.surfaces, doc, None)?;
        return Ok(SetbackFill {
            hole,
            sheet: sheet_body,
            made: FillMade::Graph(GraphMade {
                faces,
                rims,
                degree: fill.degree,
            }),
        });
    }
    let n = hole.sections.len();
    let mut sides = Vec::with_capacity(2 * n);
    let mut neighbours = Vec::with_capacity(2 * n);
    for (section, spring) in hole.sections.iter().zip(&hole.springs) {
        sides.push(PatchSide::new(section.curve.clone(), section.over));
        neighbours.push(section_neighbour(section)?);
        let (side, neighbour) = spring_side(body, spring)?;
        sides.push(side);
        neighbours.push(neighbour);
    }
    let doc = Document::with_resolution(body.resolution());
    let made = PlainCx::metered(budget, &doc, stop, |cx| {
        n_sided_tangent(&sides, &neighbours, cx)
    })?;
    Ok(SetbackFill {
        hole,
        sheet: made.body,
        made: FillMade::Tangent(made.faces),
    })
}

/// The graph fill's sides of `hole` ([`setback_fill`]): `None` unless it has three or more
/// sections, each a ball's arc between planes, and every spring is a parabola.
fn graph_sides(body: &Brep, hole: &SetbackHole) -> Option<Vec<FillSide>> {
    if hole.sections.len() < 3
        || !hole
            .springs
            .iter()
            .all(|s| matches!(s.form, SpringForm::Parabola { .. }))
    {
        return None;
    }
    hole.sections
        .iter()
        .map(|section| {
            let SectionForm::Arc { centre, .. } = section.form else {
                return None;
            };
            let [face, _] = section.faces;
            Some(FillSide {
                section: arc_bezier(centre, section.ends)?,
                toward: -section.along,
                face: FacePlane {
                    point: section.ends[0],
                    normal: outward(body, face)?,
                },
            })
        })
        .collect()
}

/// The shorter arc about `centre` from `ends[0]` to `ends[1]`, a rational quadratic Bezier's
/// homogeneous points: its middle point where the ends' tangents cross, of weight the cosine
/// of half its angle.
fn arc_bezier(centre: Point3, [p, q]: [Point3; 2]) -> Option<Vec<[f64; 4]>> {
    let (a, b) = (p - centre, q - centre);
    let cos = a.normalized()?.as_vec().dot(b.normalized()?.as_vec());
    let short = cos > -1.0;
    if !short {
        return None;
    }
    let w = scx_num::vector3d::sqrt(0.5 * (1.0 + cos));
    let m = centre + (a + b) * (1.0 / (1.0 + cos));
    Some(vec![
        [p.x, p.y, p.z, 1.0],
        [w * m.x, w * m.y, w * m.z, w],
        [q.x, q.y, q.z, 1.0],
    ])
}

/// The fill a blend pass builds at a setback corner, as the pass takes it in.
#[derive(Debug, Clone)]
pub(crate) struct CornerFill {
    /// The hole.
    pub hole: SetbackHole,
    /// The fill's sheet.
    pub sheet: Brep,
    /// Its faces; one without an edge on the hole has the normal side of the faces before it.
    pub faces: Vec<FaceId>,
    /// For each side of the hole (side `2i` section `i`, side `2i + 1` spring `i`) its edges in
    /// the sheet, in the loop's order.
    pub rims: Vec<Vec<EdgeId>>,
    /// For each side, the proved bound of its edges' distance from the hole's curve; none where
    /// the fill has its own springs.
    pub sides: Vec<SpanBound>,
}

impl From<SetbackFill> for CornerFill {
    fn from(f: SetbackFill) -> Self {
        match f.made {
            FillMade::Graph(g) => Self {
                hole: f.hole,
                sheet: f.sheet,
                faces: g.faces,
                rims: g.rims,
                sides: Vec::new(),
            },
            FillMade::Tangent(t) => Self {
                hole: f.hole,
                sheet: f.sheet,
                faces: t.fill.faces,
                rims: t.outer.iter().map(|j| j.edges.to_vec()).collect(),
                sides: t.fill.sides,
            },
        }
    }
}

/// The fill a blend pass builds at a setback corner (rows `PT12`, PF901 group 16, PF911,
/// PF1005), its route decided from the asks and the faces: the order-2 one between planes
/// ([`planar_fill`]) where rounds of a Gⁿ section meet along lines between planes
/// ([`smooth_planar`]), of either convexity or both; [`setback_fill`]'s where no round is of a
/// Gⁿ section; else, a Gⁿ round under an inexact fit, beside a face that is not a plane, or
/// at a corner of rounds alone with a circle or a law among them, refused ([`gn_refusal`]),
/// and at a turn or a join [`setback_fill_g2`]'s. A Gⁿ round's section is the round's own at
/// the setback, so the round's face ends on the fill's side exactly.
pub(crate) fn corner_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFill, FillError> {
    if smooth_planar(body, plan, asks, corner) {
        return order2_fill(body, plan, asks, corner, opts, &mut Work { budget, stop });
    }
    let smooth = corner.blended().iter().any(|&e| {
        ask_of(plan, asks, e).is_some_and(|a| matches!(a.section, Section::Smooth { .. }))
    });
    // beside a curved face (#2343) the G1 fill is built only where it is certified, as the
    // pin's is ([`certify`])
    if !smooth
        && let Some(curved) =
            curved_setbacks(body, plan, asks, corner, opts).map_err(HoleError::from)?
    {
        let fill = setback_fill(body, plan, asks, corner, opts, budget, stop)?;
        certify(&curved, &fill.sheet, fill.faces()).map_err(FillError::Curved)?;
        return Ok(fill.into());
    }
    let fill = if smooth {
        needs_exact(plan, asks, corner, opts)?;
        gn_refusal(body, plan, asks, corner)?;
        setback_fill_g2(body, plan, asks, corner, opts, budget, stop)?
    } else {
        grown_fill(body, plan, asks, corner, opts, budget, stop)?
    };
    Ok(fill.into())
}

/// [`setback_fill`], its rule's setbacks grown where the graph fill is not certified at them
/// (the pin's `make_setback_topology` with `certified_scale`, the fork's f1d81f4 and 20b1c01):
/// to the least scale on the grid of thousandths up to 2 whose fill builds, its neighbour
/// below failing ([`search_scale`], not proved least), each setback held at its most, the
/// edge's room less a quarter of its radius, or its own where that is longer. Setbacks asked
/// at the corner are not grown: their fill is refused. The fills the search builds are kept,
/// so the one taken is not built again.
///
/// # Errors
///
/// As [`setback_fill`]; [`PlanarFillRefusal::NotCertified`] where no scale up to 2 builds.
fn grown_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackFill, FillError> {
    let not_certified = FillError::Planar(PlanarFillRefusal::NotCertified);
    match setback_fill(body, plan, asks, corner, opts, budget, stop) {
        Err(e) if e == not_certified => {}
        made => return made,
    }
    let v = corner.vertex();
    if corner.blended().iter().any(|&e| opts.asked(e, v).is_some()) {
        return Err(not_certified);
    }
    // each round's most: its room less a quarter of its radius, or its own setback
    let hole = setback_hole(body, plan, asks, corner, opts)?;
    let mut most = Vec::with_capacity(hole.sections.len());
    for (section, set) in hole.sections.iter().zip(&hole.setbacks) {
        let SectionForm::Arc { radius, .. } = section.form else {
            return Err(not_certified);
        };
        let room = room(body, plan, asks, opts, set.edge, v).map_err(HoleError::Setback)?;
        most.push((set.edge, set.chosen.mm().max(room - 0.25 * radius.mm())));
    }
    let at = |k: f64| -> Result<BlendOptions, FillError> {
        let mut at = scaled_options(body, plan, asks, corner, opts, k)?;
        for s in &mut at.setbacks {
            if let Some(&(_, m)) = most.iter().find(|(e, _)| *e == s.edge) {
                s.distance = Length::from_mm(s.distance.mm().min(m));
            }
        }
        Ok(at)
    };
    let mut built = Vec::new();
    let search = search_scale(ScaleGrid::THOUSANDTHS, Monotone::unproven(), |k| {
        // the corner's own setbacks have just failed
        if k == 1.0 {
            return Ok(false);
        }
        match setback_fill(body, plan, asks, corner, &at(k)?, budget, stop) {
            Ok(fill) => {
                built.push((k, fill));
                Ok(true)
            }
            Err(FillError::Planar(_) | FillError::Hole(HoleError::Pinched { .. })) => Ok(false),
            Err(e) => Err(e),
        }
    })?;
    match search.found {
        ScaleFound::At { scale, .. } => built
            .into_iter()
            .find(|(k, _)| *k == scale)
            .map(|(_, fill)| fill)
            .ok_or(defect("the grown fill")),
        ScaleFound::Nowhere { .. } => Err(not_certified),
    }
}

/// The corners of Gⁿ rounds the pin builds no Setback at (`classify_setback`; PF1005), from
/// the asks and the faces alone: a round beside a face that is not a plane
/// ([`FillError::BelowG2`]; the pin's setback there is circular rounds' G1 fill, smlib#85);
/// at a corner of three or more rounds and nothing else, which [`smooth_planar`] has not
/// taken, a circular round ([`FillError::UnlikeSections`]) or a size that is not one radius
/// ([`HoleError::NotCircle`]; the pin's rounds there are of a constant radius).
fn gn_refusal(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<(), FillError> {
    // the pin's order: the rounds, then the faces
    if corner.others().is_empty() && corner.blended().len() >= 3 {
        for &edge in corner.blended() {
            let ask = ask_of(plan, asks, edge).ok_or(defect("a round without an ask"))?;
            if ask.size.radius().is_none() {
                return Err(FillError::Hole(HoleError::NotCircle { edge }));
            }
            if !matches!(ask.section, Section::Smooth { .. }) {
                return Err(FillError::UnlikeSections { edge });
            }
        }
    }
    match curved_face(body, corner) {
        Some(face) => Err(FillError::BelowG2 { face }),
        None => Ok(()),
    }
}

/// The order-2 fill of a corner of rounds of one Gⁿ section between planes
/// ([`smooth_planar`]), proved clear of its faces. At a corner of one convexity the least
/// degree certified to bend one way ([`certify`]) is taken; where none is, the least that
/// builds, its sheet's inner edges recorded as owing that certificate
/// ([`Owed::ConvexFill`]): the pin builds that fill too, its certificate a degree preference
/// only (#13775). A corner of both convexities asks no shape beyond the fold test every fill
/// is held to.
fn order2_fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    work: &mut Work<'_>,
) -> Result<CornerFill, FillError> {
    needs_exact(plan, asks, corner, opts)?;
    let mut hole = hole(body, plan, asks, corner, opts, true)?;
    let mut memo = SectionMemo::new();
    let mut sides = Vec::with_capacity(hole.sections.len());
    for section in &mut hole.sections {
        let [face, _] = section.faces;
        let smooth = ask_of(plan, asks, section.edge).map(|a| a.section);
        let smooth = smooth.ok_or(defect("a round without an ask"))?;
        let curve = round_section(body, section, smooth, &mut memo)?.0;
        sides.push(FillSide {
            section: one_span(&curve)?,
            toward: -section.along,
            face: FacePlane {
                point: section.ends[0],
                normal: outward(body, face).ok_or(FillError::NotPlane { face })?,
            },
        });
    }
    let tolerance = body.resolution().approx().mm();
    let vertex = body.vertex(corner.vertex()).map(scx_brep::Vertex::point);
    let vertex = vertex.ok_or(defect("the corner's vertex"))?;
    let fill = match certify::axis(&sides) {
        Some(e) => {
            let mut convex = |nets: &[HomNet], work: &mut Work<'_>| {
                let marks = certify::sides_on_planes(&sides, nets);
                certify::certified_convex(nets, &marks, e, work)
            };
            planar_fill(&sides, tolerance, &mut convex, work)?
        }
        None => planar_fill(&sides, tolerance, &mut |_, _| Ok(true), work)?,
    };
    if !clear_of_faces(&sides, &fill.nets, vertex, tolerance, work)? {
        return Err(FillError::Planar(PlanarFillRefusal::ReachesFace));
    }
    let doc = Document::with_resolution(body.resolution());
    let owed = (!fill.shaped).then_some(Owed::ConvexFill);
    let FillSheet { body, faces, rims } = sheet(&fill.surfaces, doc, owed)?;
    Ok(CornerFill {
        hole,
        sheet: body,
        faces,
        rims,
        sides: Vec::new(),
    })
}

/// A one-span section's homogeneous points.
fn one_span(curve: &NurbsCurve<3>) -> Result<Vec<[f64; 4]>, FillError> {
    let points = curve.points();
    if points.len() != curve.degree() + 1 {
        return Err(defect("a section of more than one span"));
    }
    Ok(match curve.weights() {
        Some(weights) => {
            let points = points.iter().zip(weights);
            points
                .map(|(&[x, y, z], &w)| [x * w, y * w, z * w, w])
                .collect()
        }
        None => points.iter().map(|&[x, y, z]| [x, y, z, 1.0]).collect(),
    })
}

/// The hole at a turn's or a join's `corner` under `opts` filled for G2 (module docs): rounds
/// of a Gⁿ or a circular section between planes, each Gⁿ side the round's own section at the
/// setback with the round's sweep as its neighbour. [`corner_fill`] has refused a Gⁿ round
/// under an inexact fit and the corners [`gn_refusal`] names. Each certificate piece is one
/// unit of `budget` and polls `stop`.
///
/// # Errors
///
/// [`FillError::Net`] over the station's or section's error where a Gⁿ section is not made;
/// [`FillError::Hole`] as [`setback_hole`] (rounds of a Gⁿ section taken too);
/// [`FillError::Patch`] as [`n_sided_curvature`]; [`FillError::NotPlane`] where a spring's
/// face is not a plane.
fn setback_fill_g2(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SetbackFill, FillError> {
    let mut hole = hole(body, plan, asks, corner, opts, true)?;
    let n = hole.sections.len();
    let mut sides = Vec::with_capacity(2 * n);
    let mut neighbours = Vec::with_capacity(2 * n);
    let mut memo = SectionMemo::new();
    for (section, spring) in hole.sections.iter_mut().zip(&hole.springs) {
        match ask_of(plan, asks, section.edge).map(|a| a.section) {
            Some(smooth @ Section::Smooth { .. }) => {
                let (_, axis) = round_section(body, section, smooth, &mut memo)?;
                neighbours.push(Neighbour::Sweep { axis });
            }
            _ => neighbours.push(section_neighbour(section)?),
        }
        sides.push(PatchSide::new(section.curve.clone(), section.over));
        let (side, neighbour) = spring_side(body, spring)?;
        sides.push(side);
        neighbours.push(neighbour);
    }
    let doc = Document::with_resolution(body.resolution());
    let made = PlainCx::metered(budget, &doc, stop, |cx| {
        n_sided_curvature(&sides, &neighbours, cx)
    })?;
    Ok(SetbackFill {
        hole,
        sheet: made.body,
        made: FillMade::Tangent(made.faces.tangent),
    })
}

/// Refuses a Gⁿ round under a fit other than exact.
fn needs_exact(
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<(), FillError> {
    if opts.fit == NetFit::Exact {
        return Ok(());
    }
    for &edge in corner.blended() {
        if let Some(Section::Smooth { order, .. }) = ask_of(plan, asks, edge).map(|a| a.section) {
            let cause = NetError::ContactNeedsExact {
                fit: opts.fit,
                order,
            };
            return Err(FillError::Net { edge, cause });
        }
    }
    Ok(())
}

/// The first face of `corner`'s rounds that is not a plane, in the rounds' order and each
/// round's fin order.
fn curved_face(body: &Brep, corner: &Corner) -> Option<FaceId> {
    corner
        .blended()
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        .find(|&f| {
            body.face(f)
                .is_some_and(|x| !matches!(x.surface(), Surface::Plane(_)))
        })
}

/// Puts the round's own Gⁿ section in place of `section`'s circle ([`smooth_section`]), over
/// `[0, 1]`; with it and the circle's axis.
fn round_section(
    body: &Brep,
    section: &mut HoleSection,
    smooth: Section,
    memo: &mut SectionMemo,
) -> Result<(Arc<NurbsCurve<3>>, Vec3), FillError> {
    let (Curve::Circle(circle), SectionForm::Arc { centre, radius }) =
        (&section.curve, section.form)
    else {
        return Err(FillError::Hole(HoleError::NotCircle { edge: section.edge }));
    };
    let axis = circle.frame().z().as_vec();
    let curve = smooth_section(body, section, (centre, radius), axis, smooth, memo)?;
    let curve = Arc::new(curve);
    section.curve = Curve::Nurbs(curve.clone());
    section.over = Extent1d::new(0.0, 1.0).ok_or(defect("the unit interval"))?;
    Ok((curve, axis))
}

/// The Gⁿ section of `section`'s round (direction `axis` along its edge) at the setback:
/// the round's blend between its two planes, the spine the edge's line, each rail the line
/// through its rail end along the edge in the plane's uv, the ball's radius, `smooth`; its
/// section at the station in the section's plane ([`Blend::section_at`]), from `ends[0]`
/// to `ends[1]` as the arc runs.
fn smooth_section(
    body: &Brep,
    section: &HoleSection,
    (centre, radius): (Point3, Length),
    axis: Vec3,
    smooth: Section,
    memo: &mut SectionMemo,
) -> Result<NurbsCurve<3>, FillError> {
    let edge = section.edge;
    let net = |cause| FillError::Net { edge, cause };
    let mut supports = Vec::with_capacity(2);
    for (end, face) in section.ends.into_iter().zip(section.faces) {
        let Some(Surface::Plane(plane)) = body.face(face).map(|x| x.surface().clone()) else {
            return Err(FillError::NotPlane { face });
        };
        let f = plane.frame();
        let (o, x, y, z) = (f.origin(), f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
        let uv = Point2::new((end - o).dot(x), (end - o).dot(y));
        let rail = Line2::new(uv, Vec2::new(axis.dot(x), axis.dot(y)))
            .map_err(|_| defect("a rail along the edge"))?;
        let side = if (centre - end).dot(z) > 0.0 {
            Side::Front
        } else {
            Side::Back
        };
        supports.push(Support::new(
            Arc::new(Surface::Plane(plane)),
            side,
            Curve2::Line(rail),
        ));
    }
    let [s0, s1] = <[Support; 2]>::try_from(supports).map_err(|_| defect("two supports"))?;
    // the edge's point in the section's plane: from the first rail end along its plane,
    // square to the edge, to the second plane (through the second rail end)
    let [p, q] = section.ends;
    let [n0, n1] = section.faces.map(|f| plane_normal(body, f));
    let (n0, n1) = (n0?, n1?);
    let u = axis.cross(n0);
    let foot = p + u * ((q - p).dot(n1) / u.dot(n1));
    let spine = Line::new(foot, axis).map_err(|_| defect("the section's spine"))?;
    let blend = Blend::new(
        [s0, s1],
        Curve::Line(spine),
        BallSize::Constant(radius),
        smooth,
    )
    .map_err(|_| defect("the round's blend"))?;
    let station = blend
        .station_in(0.0, &mut StationCache::new())
        .map_err(|e| net(NetError::Station(e)))?;
    let curve = blend
        .section_at(&station, memo)
        .map_err(|e| net(NetError::Section(e)))?;
    Ok(curve.curve().clone())
}

/// What lies across a section's side of the fill: an arc's round, the cylinder about the
/// ball's centre along the edge; a chord's chamfer, its plane (row `BL14g`).
fn section_neighbour(section: &HoleSection) -> Result<Neighbour, FillError> {
    match (section.form, &section.curve) {
        (SectionForm::Arc { centre, .. }, Curve::Circle(circle)) => Ok(Neighbour::Cylinder {
            origin: centre,
            axis: circle.frame().z().as_vec(),
        }),
        (SectionForm::Chord { normal, .. }, Curve::Line(_)) => Ok(Neighbour::Plane { normal }),
        _ => Err(FillError::Hole(HoleError::NotCircle { edge: section.edge })),
    }
}

/// A defect of the fill's own construction.
pub(crate) const fn defect(why: &'static str) -> FillError {
    FillError::Patch(PatchError::Defect { why })
}

/// A spring's side of the fill and what lies across it: its face's plane; across a turn's
/// sharp edge ([`SpringForm::Crease`], row `BL14f`) its own creased curve, and the mitre
/// plane, so the fill's cross direction at the crease lies between the two faces (G0 there).
fn spring_side(body: &Brep, spring: &Spring) -> Result<(PatchSide, Neighbour), FillError> {
    match spring.form {
        SpringForm::Crease { normal, .. } => Ok((
            PatchSide::new(spring.curve.clone(), spring.over),
            Neighbour::Plane { normal },
        )),
        // on a curved face (#2343): the face itself, which the side runs on any way
        SpringForm::Curved { face } => Ok((
            PatchSide::new(spring.curve.clone(), spring.over),
            match face {
                CurvedFace::Round {
                    origin,
                    axis,
                    radius,
                    slope,
                } => Neighbour::Cone {
                    origin,
                    axis,
                    radius,
                    slope,
                },
                CurvedFace::Sphere { centre, .. } => Neighbour::Sphere { centre },
            },
        )),
        _ => Ok((
            bezier(spring)?,
            Neighbour::Plane {
                normal: plane_normal(body, spring.faces[0])?,
            },
        )),
    }
}

/// The spring as its Bezier over `[0, 1]` ([`Spring::controls`]): the parabola `P, X, Q`
/// itself, or a join's cubic.
fn bezier(spring: &Spring) -> Result<PatchSide, FillError> {
    let controls: Vec<[f64; 3]> = spring.controls().iter().map(|p| p.to_array()).collect();
    let degree = controls.len().saturating_sub(1);
    let mut knots = vec![0.0; degree + 1];
    knots.resize(2 * (degree + 1), 1.0);
    let knots =
        KnotVector::new(degree, knots).map_err(|e| FillError::Patch(PatchError::Compatible(e)))?;
    let curve = NurbsCurve::new(knots, controls, None)
        .map_err(|e| FillError::Patch(PatchError::Compatible(e)))?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(FillError::Patch(PatchError::Defect {
        why: "the unit interval",
    }))?;
    Ok(PatchSide::new(Curve::Nurbs(Arc::new(curve)), unit))
}

/// The normal of a plane face.
fn plane_normal(body: &Brep, face: FaceId) -> Result<Vec3, FillError> {
    let x = body.face(face).ok_or(FillError::NotPlane { face })?;
    match x.surface() {
        Surface::Plane(p) => Ok(Vec3::from(p.normal(Point2::new(0.0, 0.0)))),
        _ => Err(FillError::NotPlane { face }),
    }
}

/// The least scale on `grid` of the setbacks at `corner` under `opts` at which the hole has a
/// fill that builds and is G1 ([`setback_fill`], [`SetbackFill::is_g1`]): `BL14a`'s
/// [`search_scale`] with that predicate as it is. A pinched hole, or a graph fill refused
/// ([`FillError::Planar`]), fails the predicate. G1 is not proved monotone in
/// the scale, so the answer is [`ScaleClaim::Unproven`](crate::ScaleClaim::Unproven) unless
/// the grid's first scale holds.
///
/// # Errors
///
/// Any [`setback_fill`] error but [`HoleError::Pinched`] and [`FillError::Planar`], at the
/// first scale it meets.
#[allow(clippy::too_many_arguments)] // the corner's inputs, the grid and the limits
pub fn g1_scale(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    grid: ScaleGrid,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ScaleSearch, FillError> {
    search_scale(grid, Monotone::unproven(), |k| {
        let at = scaled_options(body, plan, asks, corner, opts, k)?;
        match setback_fill(body, plan, asks, corner, &at, budget, stop) {
            Ok(fill) => Ok(fill.is_g1()),
            Err(FillError::Hole(HoleError::Pinched { .. }) | FillError::Planar(_)) => Ok(false),
            Err(e) => Err(e),
        }
    })
}

#[cfg(test)]
mod tests;
