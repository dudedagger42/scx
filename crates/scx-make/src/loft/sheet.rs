// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09: `solidcore-ops/src/sweep.rs` (`loft_sheet`,
// `skinned_sheet`), `solidcore-kernel/src/primitive/primitive_creation/p3/construct.rs` (the
// skin's `align_section_loop` and its section planes) and
// `solidcore-sweep/src/sweep/loft_sections/open.rs` (`match_open_loft_sections` without
// connectors: `halve_pieces`, `runs_against`).
// Upstream record (verbatim from the last): Upstream: none (not in SMLib). SolidCraft's open
// Surface Loft sections, moved into the kernel so no application builds it.
// Changes: the sheet is the solid loft's skin and is cut into faces by the solid loft's writer
// ([`Grid`]), which makes flat walls planes. Closed plane sections are skinned at the
// parameters the solid's are (`slab`; the pin's sheet is always at chord lengths), so the
// sheet's walls are the solid's. An open section's piece is halved by length, not by its parameter.
// Sections that meet inside the sheet, or whose flat walls cross themselves, are refused (the
// pin writes a sheet that touches itself). Errors are typed.

//! Sheets lofted through sections given curve by curve ([`loft_sheet`]), and through open
//! planar sections that need matching first ([`loft_open`]); task `PF123`.
//!
//! - **Columns.** Curve `k` of every section is over `[k, k + 1]`, so the sheet's column `k`
//!   joins the sections' curves `k`.
//! - **Closed sections** (each one's end at its start, within the resolution) give a sheet that
//!   runs round, with a seam where a section is one smooth curve. A plane section that faces
//!   back against the one before is turned round, and one turned round or not parallel to it is
//!   started at the joint (or the knot of a section that is one curve) where it lies nearest it.
//! - **Faces.** The skin is cut where its direction jumps, along the sections and across them:
//!   columns that run on into each other are one face. A face is traced to the curves of every
//!   section its column covers.
//! - **Across.** A last section that is the first again closes the sheet across them.
//! - **Ends.** A first or last section that is a point gives a sheet that closes on it, and so
//!   does an open sheet's side whose curves start, or end, at one point.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, FinishCause, OrientationCause};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_surface::{Plane, Surface};

use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::fit::Edge;
use scx_nurbs_surface::skin::{Skin, Skinned, skin};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::build::LoftEnd;
use super::build::{LoftCertificate, MAX_DEGREE};
use super::connect::{Connector, SectionPoint, along_open, one_or_two, pinned, spots};
use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::grid::{Grid, Points, mean, one_point};
use super::leave::{Leave, leaves_of, left};
use super::nurbs::{self, Ends};
use super::pair::Mark;
use super::runs::{RunSection, end, moved, strip_runs, whole};
use super::section::{Piece, Placed, Section, faces_back, nearest, pieces_in, stations};
use super::slab::{SectionPlane, skinned};
use super::two_rails::unit;
use super::warp::points_of;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};
use crate::nurbs_form::{FormFault, exact_form};
use crate::{Made, PatchSide};

/// The most curves the sections of a lofted sheet may have in all.
pub const MAX_SECTION_CURVES: usize = 16_384;

/// How far (as a sine) two closed sections' normals may be apart for their planes to be parallel.
const PARALLEL: f64 = 1e-12;
/// Points read in each knot span of a closed section for its area and its middle.
const SPAN_SAMPLES: usize = 8;
/// How far (relative) two sections' weights may differ and be one: how they change round two
/// closed sections, and a last section's and the first's that it returns to.
const SAME_WEIGHTS: f64 = 1e-12;

/// The faces of a lofted sheet.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftSheet {
    /// Column after column along the sections, each from the first section to the last.
    pub faces: Vec<SheetFace>,
    /// What is proved of the skin.
    pub certificate: LoftCertificate,
}

/// A face of a lofted sheet and where it comes from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SheetFace {
    /// The face.
    pub face: FaceId,
    /// The sections' curves its column covers, by section and then by curve.
    pub sources: Vec<SectionCurve>,
}

/// A curve of a section as it was given.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SectionCurve {
    /// Which section.
    pub section: usize,
    /// Which of its curves.
    pub curve: usize,
}

/// A section ready to skin: one curve with piece `j` over `[j, j + 1]`, and the given curves
/// each piece comes from: one, or those of its run.
struct Row {
    curve: NurbsCurve<3>,
    sources: Vec<Vec<SectionCurve>>,
    /// A point of its plane and the plane's normal, for a closed plane section.
    plane: Option<(Point3, Vec3)>,
}

/// The sheet through `sections`, in order, of degree `degree` across them (or one less than
/// their count, if that is lower).
///
/// Every section has as many curves as the first, each ending where the next starts within the
/// resolution, and the sections are all closed or all open ([module](self)). The sheet passes
/// through every section's curves; a column's faces are traced to them.
///
/// `leaves` turn and stretch the sheet where it leaves its first section and reaches its last
/// ([`Leave`], the pin's `loft_sheet_leaving`): with either not the default, both ends are
/// conditioned against the free sheet and the sheet is cubic across the sections; with both the
/// default it is the free sheet.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError::Refused`]: fewer than two sections, a degree that is
/// not 1, 2 or 3 ([`LoftRefusal::Degree`]), curves missing or too many
/// ([`LoftRefusal::Count`], [`LoftRefusal::TooManyCurves`]), a curve with no exact NURBS form
/// ([`LoftRefusal::Form`]), not finite or of no length, a [`LoftRefusal::Gap`], open and closed
/// sections together ([`LoftRefusal::Mixed`]), neighbouring sections that are one
/// ([`LoftRefusal::SectionsTogether`]), sections that meet at a point which is not a whole end
/// of the sheet ([`LoftRefusal::SectionsMeet`]), and a flat wall that crosses itself or has no
/// area ([`LoftRefusal::Folded`]); for `leaves`, those of [`Leave`] (a strength or an angle out
/// of range, [`LoftRefusal::LeaveBesideSquare`] aside), an angle at a section that does not lie
/// in a plane ([`LoftRefusal::LeaveOffPlane`]) or that turns the sheet into it
/// ([`LoftRefusal::LeaveTurnedFlat`]), a sheet not proved free of folds
/// ([`LoftRefusal::LeaveFolds`]), and a degree below the cubic ([`LoftRefusal::LeaveDegree`]).
pub fn loft_sheet(
    sections: &[Vec<PatchSide>],
    degree: usize,
    leaves: [Leave; 2],
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    let (chains, leaves) = chains(sections, degree, leaves, cx)?;
    let (rows, round) = rows(chains, cx.doc.resolution().zone().mm())?;
    sheet(&rows, round, degree, leaves, cx)
}

/// [`loft_sheet`]'s sections checked and read as chains, and its leaves.
fn chains<S: AsRef<[PatchSide]>>(
    sections: &[S],
    degree: usize,
    leaves: [Leave; 2],
    cx: &Cx<'_>,
) -> Result<(Vec<Chain>, Option<[Leave; 2]>), MakeError> {
    let refused = |r| MakeError::from(LoftError::Refused(r));
    if sections.len() < 2 {
        return Err(refused(LoftRefusal::TooFewSections {
            count: sections.len(),
        }));
    }
    if !(1..=MAX_DEGREE).contains(&degree) {
        return Err(refused(LoftRefusal::Degree { degree }));
    }
    let leaves = leaves_of(leaves.map(LoftEnd::Leave))?;
    // The conditioned sheet is cubic: the free one must be the cubic one too, or the default
    // leave would not be the free sheet.
    let across = sections.len() - 1;
    if leaves.is_some() && degree.min(across) != across.min(MAX_DEGREE) {
        return Err(refused(LoftRefusal::LeaveDegree {
            degree,
            sections: sections.len(),
        }));
    }
    let first = sections.first().map_or(0, |s| s.as_ref().len());
    for (section, s) in sections.iter().map(AsRef::as_ref).enumerate() {
        if s.is_empty() || s.len() != first {
            return Err(refused(LoftRefusal::Count {
                section,
                count: s.len(),
            }));
        }
    }
    few_enough(first.saturating_mul(sections.len()))?;
    let zone = cx.doc.resolution().zone().mm();
    let mut chains = Vec::with_capacity(sections.len());
    for (section, s) in sections.iter().map(AsRef::as_ref).enumerate() {
        cx.stop.check()?;
        chains.push(Chain::new(section, s, zone)?);
    }
    Ok((chains, leaves))
}

/// The chains as the rows of a skin, and whether they close round.
fn rows(mut chains: Vec<Chain>, zone: f64) -> Result<(Vec<Row>, bool), MakeError> {
    let refused = |r| MakeError::from(LoftError::Refused(r));
    // A section that is a point is closed or open as the others are.
    let mut round = None;
    for (section, c) in chains.iter().enumerate() {
        let closed = c.ends(End::Start).distance(c.ends(End::End)) <= zone;
        if c.point.is_none() && *round.get_or_insert(closed) != closed {
            return Err(refused(LoftRefusal::Mixed { section }));
        }
    }
    let round = round.unwrap_or(false);
    if round {
        turn(&mut chains, zone)?;
    }
    let rows = chains
        .into_iter()
        .map(|c| c.row(round, zone))
        .collect::<Result<Vec<_>, _>>()?;
    Ok((rows, round))
}

/// The sheet through open sections in planes, in order, each a chain of segments in its
/// section's plane: of degree 3 across them, or one less than their count.
///
/// The sections need not have as many segments as each other or run the same way: the longest
/// piece of one that has fewer (the last of equal ones) is cut in half until it has the most
/// any has, and a section whose ends lie nearer those of the one before it the other way round
/// is turned. Segment `k` of a section is curve `k` of the faces' sources, halves and turned
/// sections alike. Where a section knows its curves ([`Section::with_joins`]), this is done by the
/// runs of them between corners, each one wall of the sheet
/// ([`section_runs`](super::section_runs)).
///
/// With `connectors`, each a point on every section in the order of the sections, the sheet has an
/// edge, or in a face an isoparametric line, through the points of each, and the sections are
/// brought to one count between each two of them. [`open_connectors`] tells those a sheet has.
///
/// # Errors
///
/// As [`loft_sheet`], and [`LoftRefusal::SectionClosed`] for a section whose end is at its
/// start, [`LoftRefusal::Degenerate`] for a segment of no length, and for a connector that is not
/// on a section ([`LoftRefusal::ConnectorOffSection`]), is at the end of some only
/// ([`LoftRefusal::ConnectorAtEnd`]), or meets another on some only or crosses it
/// ([`LoftRefusal::ConnectorsCoincide`], [`LoftRefusal::ConnectorsCross`]).
pub fn loft_open(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    let (rows, _) = open_rows(sections, connectors, cx)?;
    sheet(&rows, false, MAX_DEGREE, None, cx)
}

/// Where the sections of [`loft_open`]'s sheet pair, without making it: their starts, their ends
/// and between them each edge, or line in a face, through a connector or a joint of their runs.
///
/// # Errors
///
/// As [`loft_open`], for the sections and the connectors.
pub fn open_connectors(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    cx: &mut Cx<'_>,
) -> Result<Vec<Connector>, MakeError> {
    let (rows, given) = open_rows(sections, connectors, cx)?;
    let mut shown: Vec<Connector> = given
        .into_iter()
        .map(|given| Connector {
            given,
            points: Vec::with_capacity(sections.len()),
        })
        .collect();
    for (section, (s, row)) in sections.iter().zip(&rows).enumerate() {
        let (a, b) = (*s.frame.x(), *s.frame.y());
        let placed = Placed {
            origin: s.frame.origin(),
            a,
            s: b,
            n: *s.frame.z(),
            pieces: pieces_in(section, &s.frame, &s.segments, a, b)?,
        };
        for (j, c) in shown.iter_mut().enumerate() {
            let [at] = row
                .curve
                .derivs::<1>(j as f64, Approach::Above)
                .map_err(LoftError::from)?;
            let at = placed.local(Point3::from_array(at));
            let of = row.sources.get(j).or_else(|| row.sources.last());
            let near = of.into_iter().flatten().filter_map(|of| {
                let piece = *placed.pieces.get(of.curve)?;
                let along = nearest(&[piece], &[0.0], at, 0.0);
                let share = along / piece.length();
                let point = SectionPoint {
                    segment: of.curve,
                    fraction: piece.fraction_at(share),
                };
                Some((piece.point(share).distance(at), point))
            });
            let best = near.min_by(|a, b| a.0.total_cmp(&b.0));
            c.points
                .push(best.ok_or(LoftError::Defect(LoftDefect::Matching))?.1);
        }
    }
    Ok(shown)
}

/// An open section as it was drawn.
struct Open {
    placed: Placed,
    /// Its vertices, the last left out.
    marks: Vec<Mark>,
    /// The segment each piece is of.
    from: Vec<usize>,
    /// Whether the loft runs it the other way.
    turned: bool,
}

impl Open {
    fn new(section: usize, s: &Section, zone: f64) -> Result<Self, LoftError> {
        let refused = |r| Err(LoftError::Refused(r));
        let (frame, a, b) = (&s.frame, *s.frame.x(), *s.frame.y());
        let pieces = pieces_in(section, frame, &s.segments, a, b)?;
        let (Some(start), Some(end)) = (pieces.first(), pieces.last()) else {
            return refused(LoftRefusal::Count { section, count: 0 });
        };
        if start.start().distance(end.end()) <= zone {
            return refused(LoftRefusal::SectionClosed { section });
        }
        for (curve, w) in pieces.windows(2).enumerate() {
            let [p, q] = w else { continue };
            if p.end().distance(q.start()) > zone {
                return refused(LoftRefusal::Gap { section, curve });
            }
        }
        if let Some(segment) = pieces.iter().position(|p| p.length() <= zone) {
            return refused(LoftRefusal::Degenerate { section, segment });
        }
        let mark = |i| if s.joined(i) { Mark::Soft } else { Mark::Kept };
        Ok(Self {
            marks: (0..pieces.len()).map(mark).collect(),
            from: (0..pieces.len()).collect(),
            turned: false,
            placed: Placed {
                origin: frame.origin(),
                a,
                s: b,
                n: *frame.z(),
                pieces,
            },
        })
    }

    /// Where it starts and ends as the loft runs it.
    fn ends(&self) -> Option<[Point3; 2]> {
        let (s, e) = (self.placed.pieces.first()?, self.placed.pieces.last()?);
        let ends = [self.placed.world(s.start()), self.placed.world(e.end())];
        let [s, e] = ends;
        Some(if self.turned { [e, s] } else { ends })
    }

    /// The pieces a connector starts, in the order they were drawn, with each end of the section
    /// the start of a strip and the end of one.
    fn strips(&self) -> Vec<[usize; 2]> {
        let marks = self.marks.iter().enumerate().skip(1);
        let held = marks.filter(|(_, m)| matches!(m, Mark::Pinned(_)));
        let mut from = 0;
        held.map(|(i, _)| i)
            .chain([self.marks.len()])
            .map(|to| [core::mem::replace(&mut from, to), to])
            .collect()
    }
}

/// The curves of [`loft_open`]'s rows: section by section, its piece or run `j` on `[j, j + 1]`.
pub(super) fn open_curves(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    cx: &Cx<'_>,
) -> Result<Vec<NurbsCurve<3>>, MakeError> {
    let (rows, _) = open_rows(sections, connectors, cx)?;
    Ok(rows.into_iter().map(|r| r.curve).collect())
}

/// The open `sections` as the rows of a skin, with as many columns as each other, and the connector
/// at the start of each column and at the end of the last.
fn open_rows(
    sections: &[Section],
    connectors: &[Vec<SectionPoint>],
    cx: &Cx<'_>,
) -> Result<(Vec<Row>, Vec<Option<usize>>), MakeError> {
    let refused = |r| LoftError::Refused(r);
    let bad = || LoftError::Defect(LoftDefect::Matching);
    let count = sections.len();
    if count < 2 {
        return Err(refused(LoftRefusal::TooFewSections { count }).into());
    }
    let zone = cx.doc.resolution().zone().mm();
    let most = sections.iter().map(|s| s.segments.len()).max().unwrap_or(0);
    few_enough(most.saturating_mul(count))?;
    let mut open: Vec<Open> = Vec::with_capacity(count);
    for (section, s) in sections.iter().enumerate() {
        cx.stop.check()?;
        let mut o = Open::new(section, s, zone)?;
        let before = open.last().and_then(Open::ends);
        o.turned = before
            .zip(o.ends())
            .is_some_and(|(b, o)| runs_against(b, o));
        open.push(o);
    }
    let [starts, inside, ends] = held(&mut open, connectors)?;
    // How many columns each strip has where the sections are not in runs.
    let runs = sections.iter().any(|s| s.joins.is_some());
    let mut strips = vec![0; inside.len() + 1];
    for o in &open {
        let mut own = o.strips();
        if o.turned {
            own.reverse();
        }
        for (most, [from, to]) in strips.iter_mut().zip(own) {
            *most = to.saturating_sub(from).max(*most);
        }
    }
    few_enough(strips.iter().sum::<usize>().saturating_mul(count))?;
    let mut rows = Vec::with_capacity(count);
    let mut given: Vec<RunSection> = Vec::new();
    let mut held: Vec<Vec<usize>> = Vec::new();
    let mut sources: Vec<Vec<SectionCurve>> = Vec::new();
    for (section, o) in open.into_iter().enumerate() {
        cx.stop.check()?;
        let own = o.strips();
        let Open {
            mut placed,
            mut marks,
            from,
            turned,
        } = o;
        let mut pieces: Vec<(Piece, usize)> = placed.pieces.into_iter().zip(from).collect();
        if !runs {
            let mut all = Vec::with_capacity(strips.iter().sum());
            for (j, [from, to]) in own.into_iter().enumerate() {
                let j = if turned { inside.len() - j } else { j };
                let mut strip = pieces.get(from..to).ok_or_else(bad)?.to_vec();
                halve(&mut strip, *strips.get(j).ok_or_else(bad)?);
                all.extend(strip);
            }
            pieces = all;
        }
        if turned {
            pieces = pieces
                .iter()
                .rev()
                .map(|(p, of)| (p.reversed(), *of))
                .collect();
            // Piece `j` now goes on from the one that went on from it, `n - j`.
            marks.reverse();
            marks.rotate_right(1);
        }
        placed.pieces = pieces.iter().map(|&(p, _)| p).collect();
        let of = pieces
            .iter()
            .map(|&(_, curve)| SectionCurve { section, curve });
        if runs {
            let pieces = nurbs::each(&placed, Ends::Apart)?;
            let joins = marks.iter().map(|m| !m.kept()).collect();
            given.push(RunSection { pieces, joins });
            sources.push(of.collect());
            let marks = marks.iter().enumerate().skip(1);
            let held_at = marks.filter(|(_, m)| matches!(m, Mark::Pinned(_)));
            held.push(held_at.map(|(i, _)| i).collect());
            continue;
        }
        rows.push(Row {
            curve: nurbs::open(&placed)?,
            sources: of.map(|s| vec![s]).collect(),
            plane: None,
        });
    }
    if runs {
        strips.clear();
        let made = strip_runs(&given, &held, false, zone)?;
        if let (Some(runs), Some(held)) = (made.first(), held.first()) {
            let at = |i: &usize| runs.partition_point(|r| r.pieces.first() < Some(i));
            let mut from = 0;
            let to = held.iter().map(at).chain([runs.len()]);
            strips.extend(to.map(|to| to - core::mem::replace(&mut from, to)));
        }
        for (runs, of) in made.into_iter().zip(sources) {
            let sources = runs
                .iter()
                .map(|r| {
                    r.pieces
                        .iter()
                        .filter_map(|&i| of.get(i).copied())
                        .collect()
                })
                .collect();
            rows.push(Row {
                curve: whole(runs.into_iter().map(|r| r.curve), false, zone)?,
                sources,
                plane: None,
            });
        }
    }
    let mut named = vec![None; strips.iter().sum::<usize>() + 1];
    let mut joint = 0;
    let first = starts.first().copied();
    for (c, strip) in core::iter::once(first)
        .chain(inside.into_iter().map(Some))
        .zip(strips)
    {
        if let Some(x) = named.get_mut(joint) {
            *x = c;
        }
        joint += strip;
    }
    if let Some(x) = named.last_mut() {
        *x = ends.first().copied();
    }
    Ok((rows, named))
}

/// Cuts the `open` sections at the `connectors`, and gives those in the order the loft runs: at the
/// sections' starts, inside them and at their ends.
fn held(open: &mut [Open], connectors: &[Vec<SectionPoint>]) -> Result<[Vec<usize>; 3], LoftError> {
    if connectors.is_empty() {
        return Ok([const { Vec::new() }; 3]);
    }
    let drawn = open.iter().map(|o| (o.placed.pieces.as_slice(), false));
    let spots = spots(connectors, drawn)?;
    let total: Vec<f64> = open.iter().map(|o| stations(&o.placed.pieces).1).collect();
    let along: Vec<Vec<f64>> = (0..connectors.len())
        .map(|c| {
            let on = spots.iter().zip(open.iter().zip(&total));
            on.filter_map(|(s, (o, total))| {
                let along = s.get(c)?.along;
                Some(if o.turned { total - along } else { along })
            })
            .collect()
        })
        .collect();
    let same = one_or_two(&along, &vec![f64::INFINITY; open.len()])?;
    let order = along_open(&along, &total, &same)?;
    for (k, (o, on)) in open.iter_mut().zip(&spots).enumerate() {
        let cut = pinned(&o.placed.pieces, &o.marks, on, &same, false, k)?;
        (o.placed.pieces, o.marks, o.from) = (cut.pieces, cut.marks, cut.from);
    }
    Ok(order)
}

fn few_enough(count: usize) -> Result<(), LoftError> {
    if count > MAX_SECTION_CURVES {
        return Err(LoftError::Refused(LoftRefusal::TooManyCurves { count }));
    }
    Ok(())
}

/// Cuts the longest piece (the last of equal ones) in half until there are `most`.
fn halve(pieces: &mut Vec<(Piece, usize)>, most: usize) {
    while pieces.len() < most {
        let longest = pieces
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.0.length().total_cmp(&b.1.0.length()));
        let Some((i, &(piece, from))) = longest else {
            return;
        };
        let (a, b) = piece.split(0.5);
        pieces.splice(i..=i, [(a, from), (b, from)]);
    }
}

/// Whether a section from `s` to `e` runs against the one before it: its ends lie nearer that
/// one's the other way round.
fn runs_against([ps, pe]: [Point3; 2], [s, e]: [Point3; 2]) -> bool {
    s.distance(ps) + e.distance(pe) > s.distance(pe) + e.distance(ps)
}

/// A section's curves, each on `[0, 1]`, as they are turned round and restarted.
struct Chain {
    pieces: Vec<(NurbsCurve<3>, SectionCurve)>,
    /// The point the whole section is, if it is one.
    point: Option<Point3>,
    /// The middle of the area it encloses and the normal it goes round counter-clockwise, for
    /// a closed section in a plane.
    plane: Option<(Point3, Vec3)>,
}

impl Chain {
    fn new(section: usize, sides: &[PatchSide], zone: f64) -> Result<Self, LoftError> {
        let refused = |r| LoftError::Refused(r);
        let mut pieces = Vec::with_capacity(sides.len());
        for (curve, side) in sides.iter().enumerate() {
            let form = exact_form(&side.curve, side.interval).map_err(|f| match f {
                FormFault::Nurbs(e) => LoftError::from(e),
                FormFault::Unsupported | FormFault::Interval => {
                    refused(LoftRefusal::Form { section, curve })
                }
            })?;
            let finite = points_of(&form).iter().all(|p| p.is_finite())
                && form.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0));
            if !finite {
                return Err(refused(LoftRefusal::NotFinite { section }));
            }
            pieces.push((unit(&form)?, SectionCurve { section, curve }));
        }
        for w in pieces.windows(2) {
            let [(a, at), (b, _)] = w else { continue };
            if end(a, End::End).distance(end(b, End::Start)) > zone {
                return Err(refused(LoftRefusal::Gap {
                    section,
                    curve: at.curve,
                }));
            }
        }
        let all: Vec<Point3> = pieces.iter().flat_map(|(c, _)| points_of(c)).collect();
        let point = one_point(&all, zone).then(|| mean(&all));
        let short = |(c, _): &&(NurbsCurve<3>, _)| one_point(&points_of(c), zone);
        if let (None, Some((_, at))) = (point, pieces.iter().find(short)) {
            return Err(refused(LoftRefusal::Degenerate {
                section,
                segment: at.curve,
            }));
        }
        Ok(Self {
            pieces,
            point,
            plane: None,
        })
    }

    /// The section's start or end.
    fn ends(&self, which: End) -> Point3 {
        let piece = match which {
            End::Start => self.pieces.first(),
            End::End => self.pieces.last(),
        };
        piece.map_or(Point3::ORIGIN, |(c, _)| end(c, which))
    }

    /// The plane of the closed section, if it lies in one within `zone`.
    fn area(&self, zone: f64) -> Result<Option<(Point3, Vec3)>, LoftError> {
        let mut ring = Vec::new();
        for (c, _) in &self.pieces {
            for (a, b) in spans(c) {
                for k in 0..SPAN_SAMPLES {
                    let t = a + (b - a) * (k as f64 / SPAN_SAMPLES as f64);
                    ring.push(Point3::from_array(c.point(t, Approach::Above)?));
                }
            }
        }
        let middle = mean(&ring);
        let next = || ring.iter().zip(ring.iter().cycle().skip(1));
        let twice = next().fold(Vec3::new(0.0, 0.0, 0.0), |s, (&p, &q)| {
            s + (p - middle).cross(q - middle)
        });
        let Some(n) = twice.normalized().map(Vec3::from) else {
            return Ok(None);
        };
        let flat = self.pieces.iter().all(|(c, _)| {
            points_of(c)
                .iter()
                .all(|&p| (p - middle).dot(n).abs() <= zone)
        });
        if !flat || twice.length() <= zone * zone {
            return Ok(None);
        }
        let shift = next().fold(Vec3::new(0.0, 0.0, 0.0), |s, (&p, &q)| {
            let (p, q) = (p - middle, q - middle);
            s + (p + q) * p.cross(q).dot(n)
        });
        Ok(Some((middle + shift / (3.0 * twice.length()), n)))
    }

    fn reverse(&mut self) {
        self.pieces.reverse();
        for (c, _) in &mut self.pieces {
            *c = c.reversed();
        }
        if let Some((_, n)) = &mut self.plane {
            *n = -*n;
        }
    }

    /// How far the section lies from `before`: the sum of the distances at the start and the
    /// middle of each of its knot spans.
    fn apart(&self, before: &Self) -> Result<f64, LoftError> {
        let mut sum = 0.0;
        for ((c, _), (b, _)) in self.pieces.iter().zip(&before.pieces) {
            for (p, q) in spans(c) {
                for t in [p, 0.5 * (p + q)] {
                    let here = Point3::from_array(c.point(t, Approach::Above)?);
                    sum += here.distance(Point3::from_array(b.point(t, Approach::Above)?));
                }
            }
        }
        Ok(sum)
    }

    /// The closed section at each other start it can have: the joints of its curves, or the
    /// knots inside the one curve it is.
    fn starts(&self, zone: f64) -> Result<Vec<Self>, LoftError> {
        let other = |pieces| Self { pieces, ..*self };
        if let [(c, source)] = self.pieces.as_slice() {
            let knots = spans(c).into_iter().skip(1);
            return knots
                .map(|(t, _)| {
                    let (head, tail) = c.split(t)?;
                    Ok(other(vec![(unit(&tail.joined(&head, zone)?)?, *source)]))
                })
                .collect();
        }
        Ok((1..self.pieces.len())
            .map(|start| {
                let mut pieces = self.pieces.clone();
                pieces.rotate_left(start);
                other(pieces)
            })
            .collect())
    }

    /// The section as one curve; a closed one ends at its start bit for bit.
    fn row(self, round: bool, zone: f64) -> Result<Row, LoftError> {
        let (curves, sources): (Vec<_>, Vec<_>) =
            self.pieces.into_iter().map(|(c, s)| (c, vec![s])).unzip();
        let mut curve = whole(curves, round && self.point.is_none(), zone)?;
        if let Some(p) = self.point {
            curve = moved(&curve, |_| Some(p))?;
        }
        Ok(Row {
            curve,
            sources,
            plane: self.plane,
        })
    }
}

/// The knot spans of `c`.
fn spans(c: &NurbsCurve<3>) -> Vec<(f64, f64)> {
    let at: Vec<f64> = c.knot_vector().breakpoints().map(|(t, _)| t).collect();
    at.iter().copied().zip(at.iter().copied().skip(1)).collect()
}

/// Turns and restarts each closed plane section to follow the one before it ([module](self)).
fn turn(chains: &mut [Chain], zone: f64) -> Result<(), LoftError> {
    for c in chains.iter_mut().filter(|c| c.point.is_none()) {
        c.plane = c.area(zone)?;
    }
    for k in 1..chains.len() {
        let (done, rest) = chains.split_at_mut(k);
        let (Some(before), Some(now)) = (done.last(), rest.first_mut()) else {
            continue;
        };
        let (Some((m0, n0)), Some((m, n))) = (before.plane, now.plane) else {
            continue;
        };
        let back = faces_back(n0, m0, n, m);
        if back {
            now.reverse();
        }
        if back || n0.cross(n).length() > PARALLEL {
            let mut best = now.apart(before)?;
            for other in now.starts(zone)? {
                let d = other.apart(before)?;
                if d < best {
                    best = d;
                    now.pieces = other.pieces;
                }
            }
        }
    }
    Ok(())
}

/// The sheet through the matched `rows`.
fn sheet(
    rows: &[Row],
    round: bool,
    degree: usize,
    leaves: Option<[Leave; 2]>,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftSheet>, MakeError> {
    let (body, mut walls, _) = written(&[(rows, round)], degree, leaves, None, cx)?;
    let faces = walls.pop().ok_or(LoftError::Defect(LoftDefect::Matching))?;
    Ok(Made { body, faces })
}

/// [`written`]'s body, each loop's walls, and the caps.
type Written = (Brep, Vec<LoftSheet>, [Option<FaceId>; 2]);

/// [`sheet`] through each loop's rows, written into one body; with `caps` a solid, the first
/// rows' and the last rows' plane caps (each a point of its plane and the cap's outward normal,
/// or none at a row that is a point), each one face bounded by every loop's row there, the
/// first loop's the outer one.
fn written(
    loops: &[(&[Row], bool)],
    degree: usize,
    leaves: Option<[Leave; 2]>,
    caps: Option<[Option<(Point3, Vec3)>; 2]>,
    cx: &mut Cx<'_>,
) -> Result<Written, MakeError> {
    let zone = cx.doc.resolution().zone().mm();
    // every loop's skin first: a refused one costs no assembly
    let mut skins = Vec::with_capacity(loops.len());
    for &(rows, round) in loops {
        let FreeSheet {
            wires,
            v,
            mut made,
            across,
        } = free_sheet(rows, round, degree, zone, cx.stop)?;
        if let Some(leaves) = leaves {
            cx.stop.check()?;
            made = left(&wires, &v, &made.surface, leaves)?;
        }
        let points = points(&made.surface, [round, across], zone);
        met_inside(&made.surface, rows, zone)?;
        skins.push((made, points, across));
    }
    let doc = *cx.doc;
    let mut asm = match caps {
        Some(_) => Assembly::new(&doc)?,
        None => Assembly::one_sheet(&doc)?,
    };
    let mut walls = Vec::with_capacity(loops.len());
    let mut edges = Vec::with_capacity(loops.len());
    for (&(rows, round), (made, points, across)) in loops.iter().zip(skins) {
        let Skinned {
            surface, through, ..
        } = made;
        let domain = surface.domain();
        let bounds = |a, axis, b| -> Vec<f64> {
            core::iter::once(a)
                .chain(surface.cuts(axis))
                .chain(core::iter::once(b))
                .collect()
        };
        let us = bounds(domain.x_min(), ParamAxis::U, domain.x_max());
        let vs = bounds(domain.y_min(), ParamAxis::V, domain.y_max());
        let cells = Grid {
            skin: &surface,
            us: &us,
            vs: &vs,
            round,
            across,
            points,
            flat: Some(zone),
        }
        .write(&mut asm)?;
        let bands = vs.len() - 1;
        let faces = us
            .windows(2)
            .zip(cells.faces.chunks(bands))
            .flat_map(|(u, faces)| {
                let sources = sources(rows, u);
                faces.iter().map(move |&face| SheetFace {
                    face,
                    sources: sources.clone(),
                })
            })
            .collect();
        walls.push(LoftSheet {
            faces,
            certificate: LoftCertificate {
                through,
                wires: rows.len(),
                spans: Vec::new(),
                raised: Vec::new(),
            },
        });
        edges.push(cells.rows);
    }
    let mut ends = [None, None];
    for (k, cap) in caps.into_iter().flatten().enumerate() {
        let row = loops.first().and_then(|(rows, _)| match k {
            0 => rows.first(),
            _ => rows.last(),
        });
        let (Some((origin, z)), Some(row)) = (cap, row) else {
            continue;
        };
        // The cap's x along the row's start, from the plane's point.
        let x = end(&row.curve, End::Start) - origin;
        let frame = Frame::new(origin, z, x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        // The first rows' edges run against the cap's outward normal, the last's with it; a
        // hole, wound the other way round, so bounds the cap from inside.
        let rings: Vec<Vec<(EdgeId, Sense)>> = edges
            .iter()
            .filter_map(|e| e.get(k))
            .map(|edges| {
                if k == 0 {
                    edges.iter().rev().map(|&e| (e, Sense::Reversed)).collect()
                } else {
                    edges.iter().map(|&e| (e, Sense::Forward)).collect()
                }
            })
            .collect();
        if let Some(slot) = ends.get_mut(k) {
            *slot = Some(asm.face(Surface::Plane(Plane::new(frame)), &rings)?);
        }
    }
    let body = asm.finish().map_err(|e| match e {
        MakeError::Defect(Defect::Finish(FinishCause::Orientation(OrientationCause::Inward {
            ..
        }))) => LoftError::Refused(LoftRefusal::InsideOut).into(),
        e => e,
    })?;
    Ok((body, walls, ends))
}

/// The faces of a capped loft through sections given curve by curve ([`loft_capped`],
/// [`loft_capped_loops`]).
#[derive(Debug, Clone, PartialEq)]
pub struct LoftCapped {
    /// The outer loop's walls, column after column, each traced to the sections' curves it
    /// covers.
    pub walls: Vec<SheetFace>,
    /// What is proved of the outer loop's skin.
    pub certificate: LoftCertificate,
    /// Each hole's walls and what is proved of its skin, in the sections' order of holes
    /// (their curves traced as the outer loop's, by section and curve within the hole).
    pub holes: Vec<LoftSheet>,
    /// The plane caps on the first and the last section; none at a section that is a point.
    pub caps: [Option<FaceId>; 2],
}

/// The solid lofted through closed `sections` given curve by curve, of degree `degree` across
/// them, capped by planes on the first and the last (the pin's skin primitive with `cap`, task
/// make-primitives slice 4): [`loft_capped_loops`] with no holes.
///
/// # Errors
///
/// As [`loft_capped_loops`].
pub fn loft_capped(
    sections: &[Vec<PatchSide>],
    degree: usize,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftCapped>, MakeError> {
    let loops: Vec<[&[PatchSide]; 1]> = sections.iter().map(|s| [s.as_slice()]).collect();
    loft_capped_loops(&loops, degree, cx)
}

/// The solid lofted through `sections`, each its outer loop and then its holes given curve by
/// curve, of degree `degree` across them, capped by planes on the first and the last (the
/// pin's skin primitive through plane faces with holes, `create_skin_from_faces_traced`; task
/// make-primitives slices 4 and 6).
///
/// Each loop is lofted alone through its own curves in every section, as [`loft_sheet`] lofts
/// them with no leaves: an inside section need not lie in a plane (a closed wire in space).
/// Holes are paired by order: hole `k` of each section with hole `k` of the next. That is the
/// contract (the pin's): the caller orders them (the app pairs them by position before it
/// calls). The end sections must lie in planes, each loop of an end in the same one, and each
/// end is capped by one face of its plane bounded by all its loops; an end section that is a
/// point is not capped, the walls closing on it (no holes then). The outer loop is wound so
/// that its first section goes round counter-clockwise about the way the loft travels from
/// it, each hole the other way about its own; all of a loop's sections are turned round
/// together.
///
/// Nothing proves that the walls of two loops stay apart between the sections: they are the
/// caller's to keep apart, as in the pin, and walls that meet leave no valid body.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: each loop's [`loft_sheet`] refusals; and, decided
/// before any skin is made, [`LoftRefusal::Loops`] for a section with no loops or not as many as
/// the first, [`LoftRefusal::CapOpen`] for a loop that is not closed, a last section that is
/// the first, or a section of a loop that is a point where there are holes,
/// [`LoftRefusal::CapOffPlane`] for an end section not in a plane or a hole not in its outer
/// loop's plane there, [`LoftRefusal::CapFlat`] for sections all in one plane (nothing to cap),
/// [`LoftRefusal::NoSide`] for an end whose neighbour is not off its plane, and
/// [`LoftRefusal::InsideOut`] for a last section that goes round the other way from the first
/// about the way the loft travels.
pub fn loft_capped_loops<L: AsRef<[S]>, S: AsRef<[PatchSide]>>(
    sections: &[L],
    degree: usize,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftCapped>, MakeError> {
    let refused = |r| MakeError::from(LoftError::Refused(r));
    let zone = cx.doc.resolution().zone().mm();
    let count = sections.first().map_or(0, |s| s.as_ref().len());
    for (section, s) in sections.iter().enumerate() {
        let n = s.as_ref().len();
        if n == 0 || n != count {
            return Err(refused(LoftRefusal::Loops { section, count: n }));
        }
    }
    let mut loops = Vec::with_capacity(count);
    for l in 0..count {
        let of: Vec<&[PatchSide]> = sections
            .iter()
            .filter_map(|s| s.as_ref().get(l).map(AsRef::as_ref))
            .collect();
        let (mut chains, _) = chains(&of, degree, [Leave::default(); 2], cx)?;
        if count > 1 && chains.iter().any(|c| c.point.is_some()) {
            return Err(refused(LoftRefusal::CapOpen));
        }
        capped(&mut chains, zone)?;
        if l > 0 {
            for c in &mut chains {
                c.reverse();
            }
        }
        loops.push(rows(chains, zone)?);
    }
    let outer = loops.first().map_or(&[][..], |(r, _)| r.as_slice());
    let caps = cap_planes(outer)?;
    for (rows, _) in loops.iter().skip(1) {
        for (k, (cap, row)) in caps.iter().zip([rows.first(), rows.last()]).enumerate() {
            // every control point within the zone of the outer loop's cap plane: the hole's
            // curve, in their hull, too
            let on = match (cap, row) {
                (Some((m, n)), Some(row)) => points_of(&row.curve)
                    .iter()
                    .all(|&q| (q - *m).dot(*n).abs() <= zone),
                _ => false,
            };
            if !on {
                let end = if k == 0 { End::Start } else { End::End };
                return Err(refused(LoftRefusal::CapOffPlane { end }));
            }
        }
    }
    let of: Vec<(&[Row], bool)> = loops
        .iter()
        .map(|(r, round)| (r.as_slice(), *round))
        .collect();
    let (body, mut walls, caps) = written(&of, degree, None, Some(caps), cx)?;
    let holes = walls.split_off(1.min(walls.len()));
    let outer = walls.pop().ok_or(LoftError::Defect(LoftDefect::Matching))?;
    Ok(Made {
        body,
        faces: LoftCapped {
            walls: outer.faces,
            certificate: outer.certificate,
            holes,
            caps,
        },
    })
}

/// The middle of a chain's control points, or the point it is.
fn middle_of(c: &Chain) -> Point3 {
    c.point.unwrap_or_else(|| {
        let all: Vec<Point3> = c.pieces.iter().flat_map(|(c, _)| points_of(c)).collect();
        mean(&all)
    })
}

/// [`loft_capped`]'s refusals, decided on the sections before any skin, and the winding: every
/// chain turned round when the first goes round clockwise about the way the loft travels.
fn capped(chains: &mut [Chain], zone: f64) -> Result<(), LoftError> {
    let refused = |r| LoftError::Refused(r);
    for c in chains.iter() {
        if c.point.is_none() && c.ends(End::Start).distance(c.ends(End::End)) > zone {
            return Err(refused(LoftRefusal::CapOpen));
        }
    }
    let (Some(first), Some(last)) = (chains.first(), chains.last()) else {
        return Err(refused(LoftRefusal::TooFewSections { count: 0 }));
    };
    let same = first.pieces.len() == last.pieces.len()
        && first
            .pieces
            .iter()
            .zip(&last.pieces)
            .all(|((a, _), (b, _))| {
                let (p, q) = (points_of(a), points_of(b));
                p.len() == q.len() && p.iter().zip(&q).all(|(p, q)| p.distance(*q) <= zone)
            });
    if same && first.point.is_none() {
        return Err(refused(LoftRefusal::CapOpen));
    }
    let mut planes = Vec::with_capacity(chains.len());
    for (k, c) in chains.iter().enumerate() {
        let plane = match c.point {
            Some(_) => None,
            None => c.area(zone)?,
        };
        let end = if k == 0 {
            Some(End::Start)
        } else if k + 1 == chains.len() {
            Some(End::End)
        } else {
            None
        };
        if let (Some(end), None, None) = (end, c.point, plane) {
            return Err(refused(LoftRefusal::CapOffPlane { end }));
        }
        planes.push(plane);
    }
    // Every section, points too, in the first capped end's plane: nothing to cap.
    let base = planes.iter().flatten().next().copied();
    if let Some((m0, n0)) = base {
        let flat = chains.iter().zip(&planes).all(|(c, p)| {
            let along = p.is_none_or(|(_, n)| n0.cross(n).length() <= PARALLEL);
            let off = c
                .pieces
                .iter()
                .flat_map(|(c, _)| points_of(c))
                .chain(c.point)
                .all(|q| (q - m0).dot(n0).abs() <= zone);
            along && off
        });
        if flat {
            return Err(refused(LoftRefusal::CapFlat));
        }
    }
    if let ([a, b, ..], Some(Some((_, n)))) = (&*chains, planes.first()) {
        let travel = middle_of(b) - middle_of(a);
        if n.dot(travel) < 0.0 {
            for c in chains.iter_mut() {
                c.reverse();
            }
        }
    }
    Ok(())
}

/// The outward caps of the turned rows: the first's plane against the way the loft travels from
/// it, the last's along the way it arrives; none at a row that is a point.
fn cap_planes(rows: &[Row]) -> Result<[Option<(Point3, Vec3)>; 2], LoftError> {
    let middle = |r: &Row| mean(&points_of(&r.curve));
    let count = rows.len();
    let mut out = [None, None];
    for (k, (at, from, end)) in [
        (0, 1, End::Start),
        (count.saturating_sub(1), count.saturating_sub(2), End::End),
    ]
    .into_iter()
    .enumerate()
    {
        let (Some(row), Some(other)) = (rows.get(at), rows.get(from)) else {
            return Err(LoftError::Defect(LoftDefect::Matching));
        };
        let Some((m, n)) = row.plane else {
            continue;
        };
        let travel = if end == End::Start {
            middle(other) - m
        } else {
            m - middle(other)
        };
        let along = n.dot(travel);
        if along.is_nan() || along == 0.0 {
            return Err(LoftError::Refused(LoftRefusal::NoSide { end }));
        }
        if along < 0.0 {
            // the first is wound with the travel, so this one goes round the other way
            return Err(LoftError::Refused(LoftRefusal::InsideOut));
        }
        if let Some(slot) = out.get_mut(k) {
            *slot = Some((m, if end == End::Start { -n } else { n }));
        }
    }
    Ok(out)
}

/// The sheet through the matched `rows` with no end condition, as [`sheet`] conditions it.
pub(super) struct FreeSheet {
    /// The rows as compatible curves.
    pub(super) wires: CompatibleCurves<3>,
    /// Their parameters across the sheet.
    pub(super) v: Vec<f64>,
    /// The skin.
    pub(super) made: Skinned<3>,
    /// Whether the last row is the first, the sheet closing across them.
    across: bool,
}

/// The free sheet [`loft_sheet`] through `sections` at `degree` conditions with leaves, and the
/// points `at` in space, each a section's index and a point of it (a curve and the fraction of
/// its parameter interval).
///
/// # Errors
///
/// As [`loft_sheet`] with no leaves; [`LoftRefusal::PointOffSection`] for a point whose curve is
/// not there or whose fraction is not in `[0, 1]`.
pub(super) fn free_sheet_of(
    sections: &[Vec<PatchSide>],
    degree: usize,
    at: [(usize, SectionPoint); 2],
    cx: &Cx<'_>,
) -> Result<(FreeSheet, [Point3; 2]), MakeError> {
    let (chains, _) = chains(sections, degree, [Leave::default(); 2], cx)?;
    let foot = |(section, p): (usize, SectionPoint)| -> Result<Point3, LoftError> {
        let off = || LoftError::Refused(LoftRefusal::PointOffSection { section });
        let (curve, _) = chains
            .get(section)
            .and_then(|c| c.pieces.get(p.segment))
            .ok_or_else(off)?;
        if !(0.0..=1.0).contains(&p.fraction) {
            return Err(off());
        }
        Ok(Point3::from_array(
            curve.point(p.fraction, Approach::Above)?,
        ))
    };
    let feet = [foot(at[0])?, foot(at[1])?];
    let zone = cx.doc.resolution().zone().mm();
    let (rows, round) = rows(chains, zone)?;
    Ok((free_sheet(&rows, round, degree, zone, cx.stop)?, feet))
}

/// [`FreeSheet`] through `rows` of degree `degree` across them (or one less than their count).
fn free_sheet(
    rows: &[Row],
    round: bool,
    degree: usize,
    zone: f64,
    stop: &Stop,
) -> Result<FreeSheet, MakeError> {
    let refused = |r| MakeError::from(LoftError::Refused(r));
    let mut curves = wires(rows, zone)?;
    if round {
        same_seam(&curves)?;
    }
    let mut wires = CompatibleCurves::from_curves(&curves).map_err(LoftError::from)?;
    // A sheet whose last section is its first closes across them.
    let across = rows.len() > 2 && returns(&wires, zone);
    if across {
        if let [first, .., last] = curves.as_mut_slice() {
            last.clone_from(first);
        }
        wires = CompatibleCurves::from_curves(&curves).map_err(LoftError::from)?;
    }
    let columns = wires.knot_vector().point_count();
    let net = Net::new(wires.count(), columns, wires.points().to_vec()).map_err(LoftError::from)?;
    for (section, (a, b)) in net.rows().zip(net.rows().skip(1)).enumerate() {
        if together(a, b, zone) {
            return Err(refused(LoftRefusal::SectionsTogether {
                section: section + 1,
            }));
        }
    }
    let open = Skin::Open {
        start: Edge::Point,
        end: Edge::Point,
    };
    stop.check()?;
    let degree = degree.min(rows.len() - 1);
    let planes = planes(rows, round);
    let (v, made) = skinned(&wires, planes.as_deref(), round, zone, |v| {
        Ok(skin(&wires, v, degree, &open)?)
    })?;
    Ok(FreeSheet {
        wires,
        v,
        made,
        across,
    })
}

/// The rows' curves. A section that is a point is the curve of the section beside it with
/// every control point there (as the solid loft's apex), so that the sheet's lines across run
/// straight to it whatever that section's knots and weights.
fn wires(rows: &[Row], zone: f64) -> Result<Vec<NurbsCurve<3>>, LoftError> {
    let dot = |r: &Row| {
        let at = points_of(&r.curve);
        one_point(&at, zone).then(|| mean(&at))
    };
    let count = rows.len();
    let mut out = Vec::with_capacity(count);
    for (section, r) in rows.iter().enumerate() {
        let beside = match section {
            0 => rows.get(1),
            k => rows.get(k - 1),
        };
        out.push(match (dot(r), beside) {
            (Some(_), _) if section != 0 && section + 1 != count => {
                let segment = 0;
                return Err(LoftError::Refused(LoftRefusal::Degenerate {
                    section,
                    segment,
                }));
            }
            (Some(p), Some(b)) => moved(&b.curve, |_| Some(p))?,
            _ => r.curve.clone(),
        });
    }
    Ok(out)
}

/// The curves the column over `u` covers: piece `j` of a section is over `[j, j + 1]`.
fn sources(rows: &[Row], u: &[f64]) -> Vec<SectionCurve> {
    let &[a, b] = u else { return Vec::new() };
    let mut out: Vec<SectionCurve> = rows
        .iter()
        .flat_map(|r| r.sources.iter().enumerate())
        .filter(|&(j, _)| (j as f64) < b && a < (j + 1) as f64)
        .flat_map(|(_, s)| s)
        .copied()
        .collect();
    out.sort_unstable();
    // Both halves of a piece cut to match are one curve.
    out.dedup();
    out
}

/// The closed sections' planes for [`skinned`]; none unless every section is closed and in a
/// plane, or a point.
fn planes(rows: &[Row], round: bool) -> Option<Vec<SectionPlane>> {
    rows.iter()
        .map(|r| {
            if let Some((p, n)) = r.plane {
                return Some((p, Some(n)));
            }
            let at = points_of(&r.curve);
            let first = *at.first()?;
            (round && at.iter().all(|&p| p == first)).then_some((first, None))
        })
        .collect()
}

/// Refuses closed sections whose weights change round them by unlike factors: the skin's first
/// and last column are one curve at one parameter only when the factor is one number.
fn same_seam(wires: &[NurbsCurve<3>]) -> Result<(), LoftError> {
    let factor = |c: &NurbsCurve<3>| {
        c.weights()
            .and_then(|w| Some(w.last()? / w.first()?))
            .unwrap_or(1.0)
    };
    let first = wires.first().map_or(1.0, factor);
    let unlike = |c: &NurbsCurve<3>| (factor(c) - first).abs() > SAME_WEIGHTS * first;
    match wires.iter().position(unlike) {
        Some(section) => Err(LoftError::Refused(LoftRefusal::Seam { section })),
        None => Ok(()),
    }
}

/// Whether two rows of control points are one within `zone`.
fn together(a: &[[f64; 3]], b: &[[f64; 3]], zone: f64) -> bool {
    a.iter()
        .zip(b)
        .all(|(&p, &q)| Point3::from_array(p).distance(Point3::from_array(q)) <= zone)
}

/// Whether the last curve is the first: its control points and, up to rounding, its weights.
fn returns(wires: &CompatibleCurves<3>, zone: f64) -> bool {
    let n = wires.knot_vector().point_count();
    let ends = |all: usize| (0..n).zip(all - n..all);
    let points = wires.points();
    let same = |(i, j): (usize, usize)| {
        let (p, q) = (points.get(i), points.get(j));
        p.zip(q).is_some_and(|(&p, &q)| together(&[p], &[q], zone))
    };
    ends(points.len()).all(same)
        && wires.weights().is_none_or(|w| {
            ends(w.len()).all(|(i, j)| {
                let pair = w.get(i).zip(w.get(j));
                pair.is_some_and(|(a, b)| (a - b).abs() <= SAME_WEIGHTS * a)
            })
        })
}

/// The sides of the skin that are points: none round it or across it where it closes.
fn points(s: &NurbsSurface<3>, [round, across]: [bool; 2], zone: f64) -> Points {
    let net = s.points();
    let at = |side: Vec<Point3>| one_point(&side, zone).then(|| mean(&side));
    let row = |j: usize| {
        at(net
            .column(j)
            .into_iter()
            .flatten()
            .copied()
            .map(Point3::from_array)
            .collect())
    };
    let column = |i: usize| {
        at(net
            .row(i)
            .into_iter()
            .flatten()
            .copied()
            .map(Point3::from_array)
            .collect())
    };
    let open = |i: usize| if round { None } else { column(i) };
    let end = |j: usize| if across { None } else { row(j) };
    Points {
        rows: [end(0), end(net.ncols() - 1)],
        columns: [open(0), open(net.nrows() - 1)],
    }
}

/// Refuses a skin that is collapsed on a point where two of the sections' curves meet: the
/// sheet's two parts would touch there only.
fn met_inside(s: &NurbsSurface<3>, rows: &[Row], zone: f64) -> Result<(), LoftError> {
    let pieces = rows.first().map_or(0, |r| r.sources.len());
    for j in 1..pieces {
        let u = j as f64;
        if one_point(&points_of(&s.iso(ParamAxis::U, u)?), zone) {
            return Err(LoftError::Refused(LoftRefusal::SectionsMeet {
                at: [u, s.domain().y_min()],
            }));
        }
    }
    Ok(())
}
