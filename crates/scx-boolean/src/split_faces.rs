// Written for solidcorex. Apache-2.0.
//! [`split_faces`]: several faces of a body cut by several tools in one pass (`BO15b`; 75
//! §2.6, §7; the pin's `split_faces`, `O/split.rs:282`).
//!
//! The pin cuts with one tool at a time, and each tool cuts every piece the earlier ones
//! left: tool `k` is intersected with the pieces of tools `0..k`, and each cut is a merge
//! of curves on one face. Here every tool meets the asked faces as they are, and the
//! faces are written once:
//!
//! 1. **Each tool's sections.** Stages 1 to 4 of the body against the tool, over the face
//!    pairs whose body face is asked: the curves where the tool crosses each asked face,
//!    cut where they meet the face's boundary or the tool's. A plane is section's block
//!    ([`section`](crate::section)), so only its face on the plane meets the body; a
//!    cylinder, cone or sphere is one face of its own surface cut down to reach past the
//!    body (the `quadric` module); a sheet is itself. A surface tool's own seam can fall in a plane of
//!    the body, where stage 4 keeps it as an edge lying in the face and not as a crossing: it is
//!    a cut there too.
//! 2. **Where tools cross.** Two tools' sections on one face are cut where they cross.
//!    Where one section came from a plane, the crossings are closed forms: the other's
//!    signed distance from that plane is affine along a line and `c + p cos s + q sin s`
//!    along a circle or an ellipse, so its roots are exact on any face, each kept if it
//!    lies on the plane's section. Otherwise, on a planar face, lines and circles are
//!    crossed by `scx_planar::crossings`, so each crossing is certified. Sections that
//!    are one stretch (the same ends, and points along each on the other) are one cut,
//!    made by every tool on it; sections that share only part of a stretch are refused
//!    ([`SplitRefusal::ToolsOverlap`]); other crossings wait
//!    ([`SplitUnsupported::Crossing`]); two circles touching on a planar face are not
//!    answered either ([`SplitUnsupported::Touching`]): stage 5 does not yet trace them
//!    reliably.
//! 3. **What cuts nothing.** A section with an end inside the face that no other section
//!    reaches (a tool that stops short) cuts nothing off and is dropped, until none is left.
//!    When nothing is split and one was dropped, the call is refused
//!    ([`SplitRefusal::ToolStopsShort`]), as the pin refuses it.
//! 4. **One imprint.** The sections left go to stage 5 together, as
//!    [`imprint_curves`](crate::imprint_curves) hands it curves on a face: each face's edges
//!    cut where a section meets them, each section a new edge, each face traced into the
//!    regions its sections bound. The tools' faces are not in the result, and nothing is
//!    classified: the body's material and outward sense are as they were.
//! 5. **Lineage.** Each cut's edge is a part of its face (stage 5's `Origin::Face`) and is
//!    made by each tool on it: `Origin::Operand(i + 1, Face(g))` for tool `i`'s face `g`,
//!    as stage 5 names an operand's face for a boolean's section. A new vertex a cut ends
//!    at names the same, so a crossing names both tools.
//!
//! So each tool is intersected with the asked faces once, never with another tool's
//! pieces, and the body is edited once.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Draft, EdgeShape, Entity, FaceId, Operand, Origin};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Atom, CrossError, Which, crossings};
use scx_ssi::analytic::Contact;
use scx_surface::{Surface, SurfaceKind};

use crate::boolean::{Interference, NoItems, interfere_pairs, same_document};
use crate::contact::{On, Touched};
use crate::error::{BooleanDefect, BooleanError, BooleanRefusal, BooleanUnsupported};
use crate::faceface::{FaceFace, Section, face_face};
use crate::geom::{Operands, Side, face_foot};
use crate::given::Given;
use crate::imprint::{draft_defect, imprint as stage5};
use crate::imprint_curves::{place, segment, touch};
use crate::imprint_op::finish_target;
use crate::pairs::face_pairs;
use crate::points::Point;
use crate::quadric;
use crate::section;
use crate::split::{SplitRefusal, SplitUnsupported, Tool};

/// A closed conic's span is a whole turn when this long.
const FULL_TURN: f64 = core::f64::consts::TAU - 1e-9;

const fn refused(cause: SplitRefusal) -> BooleanError {
    BooleanError::Refused(BooleanRefusal::Split(cause))
}

const fn unsupported(cause: SplitUnsupported) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Split(cause))
}

const fn defect() -> BooleanError {
    BooleanError::Defect(BooleanDefect::Build)
}

/// A tool as a body to meet: section's block for a plane, a cylinder's, cone's or sphere's
/// sheet (the `quadric` module), the sheet itself.
enum Held<'a> {
    Made(Brep),
    Sheet(&'a Brep),
}

impl Held<'_> {
    const fn get(&self) -> &Brep {
        match self {
            Held::Made(b) => b,
            Held::Sheet(b) => b,
        }
    }
}

/// A section of one tool on one asked face, its ends in the merged points of all tools.
#[derive(Debug, Clone)]
struct Cut {
    tool: usize,
    face: FaceId,
    /// The tool's face it lies on.
    tool_face: FaceId,
    /// Other tools' cuts on the same stretch, merged into this one: each tool and its face.
    also: Vec<(usize, FaceId)>,
    curve: Curve,
    t: Extent1d,
    contact: Contact,
    ends: Option<[usize; 2]>,
}

/// `faces` of `body` cut where `tools` cross them, in one pass, built in `body.edit()`.
///
/// Each asked face is cut by every tool at once: where a tool crosses the face, a new
/// edge; where two tools' cuts cross on the face, a vertex they share; the face's edges
/// cut where a tool's cut meets them (so a neighbouring face gains a vertex there). The
/// pieces of each asked face are in [`Done::changes`] (`faces.split_of`), and the body's
/// material and outward sense are unchanged. Faces not asked are cut only at the vertices
/// their edges gain. A tool's cut that ends inside a face, meeting no other cut there,
/// cuts nothing off and is not written. When no tool crosses an asked face, the body is
/// returned as it was, `changes` empty.
///
/// Each new edge a tool made, and each new vertex where its cut ends, has
/// `Origin::Operand(Operand::from_raw(i + 1), Entity::Face(g))` among its origins in
/// [`Done::changes`] for tool `i`: `g` is the sheet's face the cut lies on, or for a plane
/// the face on the plane of the block it is met as (as [`section`](crate::section)'s
/// lineage names it). Tools whose cuts of a face are one stretch make one edge, and it
/// names each of them.
///
/// A [`Tool::Sheet`]'s `facing` names sides for [`split`](crate::split) and is not read
/// here.
///
/// # Errors
///
/// - [`SplitRefusal`] (as [`BooleanRefusal::Split`]): no face or no tool; a face that is
///   not the body's, or asked twice; a tool sheet that is not a sheet; two tools whose
///   cuts share part of a stretch of a face, one running on past the other; and [`SplitRefusal::ToolStopsShort`] when no face is
///   split but a tool ends inside a face (the first such tool, then face). Two tools whose
///   cuts are the same stretch are not refused: they make one edge.
/// - [`SplitUnsupported`] (as [`BooleanUnsupported::Split`]): a surface that is not a
///   plane, cylinder, cone or sphere (a torus or a NURBS surface), or two tools' cuts that may cross on a face where crossings are not computed
///   yet (a curved face, or curves other than lines and circles), or two tools' circles
///   touching on a planar face ([`SplitUnsupported::Touching`]).
/// - [`BooleanRefusal::OtherDocument`]: the body (operand 0) or tool `i`'s sheet (operand
///   `i + 1`) finished under another resolution.
/// - As [`imprint`](crate::imprint) otherwise, an error of tool `i`'s stages naming it as
///   operand `i + 1`.
pub fn split_faces(
    body: &Brep,
    faces: &[FaceId],
    tools: &[Tool<'_>],
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, BooleanError> {
    same_document(body, Operand::from_raw(0), cx)?;
    if faces.is_empty() {
        return Err(refused(SplitRefusal::NoFaces));
    }
    if tools.is_empty() {
        return Err(refused(SplitRefusal::NoTools));
    }
    let mut asked = BTreeSet::new();
    for &f in faces {
        if body.face(f).is_none() {
            return Err(refused(SplitRefusal::NotBodyFace(f)));
        }
        if !asked.insert(f) {
            return Err(refused(SplitRefusal::FaceTwice(f)));
        }
    }
    let doc = *cx.doc;
    let held = held(body, tools, cx)?;
    let mut budget = cx.budget();
    let coin = Operands { a: body, b: body }.coincidence(None, None);
    // 1. Each tool's sections on the asked faces, their ends merged across tools.
    let mut points: Vec<Point> = Vec::new();
    let mut cuts: Vec<Cut> = Vec::new();
    for (i, h) in held.iter().enumerate() {
        let Some(h) = h else { continue };
        let at = |e: BooleanError| e.at_step(operand(i));
        let ops = Operands {
            a: body,
            b: h.get(),
        };
        let mut pairs = face_pairs(ops, cx.stop).map_err(at)?;
        pairs.retain(|(fa, _)| asked.contains(fa));
        if pairs.is_empty() {
            continue;
        }
        let mut found =
            interfere_pairs(ops, pairs, &Given::NONE, &mut budget, cx.stop).map_err(at)?;
        let ff = face_face(ops, &mut found, &mut budget, cx.stop).map_err(at)?;
        let mut mapped: BTreeMap<usize, usize> = BTreeMap::new();
        for s in ff.sections {
            let [face, tool_face] = s.faces;
            if !asked.contains(&face) {
                continue;
            }
            let ends = match s.ends {
                Some(ends) => {
                    let mut out = [0; 2];
                    for (o, e) in out.iter_mut().zip(ends) {
                        *o = if let Some(&k) = mapped.get(&e) {
                            k
                        } else {
                            let p = found.points.get(e).ok_or_else(defect)?;
                            let k = merged(&mut points, p, coin);
                            mapped.insert(e, k);
                            k
                        };
                    }
                    Some(out)
                }
                None => None,
            };
            cuts.push(Cut {
                tool: i,
                face,
                tool_face,
                also: Vec::new(),
                curve: s.curve,
                t: s.t,
                contact: s.contact,
                ends,
            });
        }
        // A surface tool's own edge lying in an asked face is a cut there too: a seam
        // ruling that falls in a plane of the body (a plane through the axis, or tangent to
        // it) is not a crossing of the two surfaces, so stage 4 keeps it as a lying edge.
        if matches!(tools.get(i), Some(Tool::Surface(_))) {
            let tool_face = h
                .get()
                .faces()
                .next()
                .map(scx_brep::Face::id)
                .ok_or_else(defect)?;
            for l in &ff.lying {
                if l.side != Side::B || l.along.is_some() || !asked.contains(&l.face) {
                    continue;
                }
                let EdgeShape::Curve { curve, .. } =
                    h.get().edge(l.edge).ok_or_else(defect)?.shape()
                else {
                    continue;
                };
                let mut ends = [0; 2];
                for (o, e) in ends.iter_mut().zip(l.ends) {
                    *o = if let Some(&k) = mapped.get(&e) {
                        k
                    } else {
                        let p = found.points.get(e).ok_or_else(defect)?;
                        let k = merged(&mut points, p, coin);
                        mapped.insert(e, k);
                        k
                    };
                }
                cuts.push(Cut {
                    tool: i,
                    face: l.face,
                    tool_face,
                    also: Vec::new(),
                    curve: curve.clone(),
                    t: l.t,
                    contact: Contact::Transversal,
                    ends: Some(ends),
                });
            }
        }
    }
    // 2. Where two tools' sections cross on a face.
    let cuts = crossed(body, &held, cuts, &mut points, coin, &mut budget, cx)?;
    // 3. What cuts nothing.
    let (cuts, short) = pruned(cuts, &points);
    if cuts.is_empty() {
        if let Some((tool, face)) = short {
            return Err(refused(SplitRefusal::ToolStopsShort { tool, face }));
        }
        let (out, changes) = body.edit().finish(cx.doc).map_err(|_| defect())?;
        return Ok(Done::new(out, changes, Report::empty(budget.used())));
    }
    // 4. One imprint of every section left, over the points they use.
    let (points, cuts) = compact(points, cuts);
    let empty = Draft::new()
        .finish(&doc)
        .map_err(|_| BooleanError::Defect(BooleanDefect::Draft))?
        .0;
    let ops = Operands { a: body, b: &empty };
    let found = Interference {
        pairs: Vec::new(),
        points,
        spans: Vec::new(),
        touched: Touched::default(),
        feet: BTreeSet::new(),
        ranged: BTreeSet::new(),
    };
    let ff = FaceFace {
        sections: cuts
            .iter()
            .map(|c| Section {
                faces: [c.face, c.face],
                curve: c.curve.clone(),
                t: c.t,
                contact: c.contact,
                ends: c.ends,
                pcurves: [None, None],
                sampled: None,
                stated: None,
                near: Length::ZERO,
            })
            .collect(),
        ..FaceFace::default()
    };
    let mut m = stage5(ops, &found, &ff, doc, &mut budget, cx.stop)?;
    // 5. Lineage: each cut's edge, and each new vertex it ends at, from its tools' faces.
    if m.sections.len() != cuts.len() {
        return Err(defect());
    }
    for (c, &e) in cuts.iter().zip(&m.sections) {
        for (tool, face) in core::iter::once((c.tool, c.tool_face)).chain(c.also.iter().copied()) {
            let from = Origin::Operand(operand(tool), Entity::Face(face));
            m.draft.derive(e, from).map_err(draft_defect)?;
            for k in c.ends.into_iter().flatten() {
                let v = *m.points.get(k).ok_or_else(defect)?;
                if body.vertex(v).is_none() {
                    m.draft.derive(v, from).map_err(draft_defect)?;
                }
            }
        }
    }
    let any_split = faces
        .iter()
        .any(|f| m.pieces.get(&(Side::A, *f)).is_some_and(|p| p.len() > 1));
    if !any_split && let Some((tool, face)) = short {
        return Err(refused(SplitRefusal::ToolStopsShort { tool, face }));
    }
    finish_target(m, cx, &budget)
}

fn operand(tool: usize) -> Operand {
    Operand::from_raw(u32::try_from(tool + 1).unwrap_or(u32::MAX))
}

/// Each tool as a body to meet, `None` for a plane that misses the body.
fn held<'a>(
    body: &Brep,
    tools: &[Tool<'a>],
    cx: &Cx<'_>,
) -> Result<Vec<Option<Held<'a>>>, BooleanError> {
    let mut out = Vec::with_capacity(tools.len());
    for (i, t) in tools.iter().enumerate() {
        out.push(match *t {
            Tool::Surface(Surface::Plane(plane)) => {
                section::tool(body, plane, *cx.doc)?.map(Held::Made)
            }
            Tool::Surface(
                quadric @ (Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)),
            ) => quadric::sheet(body, quadric, *cx.doc)?.map(Held::Made),
            Tool::Surface(other) => {
                return Err(unsupported(SplitUnsupported::Surface(SurfaceKind::of(
                    other,
                ))));
            }
            Tool::Sheet { sheet, .. } => {
                same_document(sheet, operand(i), cx)?;
                if sheet.faces().len() == 0 || sheet.regions().any(scx_brep::Region::is_solid) {
                    return Err(refused(SplitRefusal::NotSheet));
                }
                Some(Held::Sheet(sheet))
            }
        });
    }
    Ok(out)
}

/// The index of `p` among `points`: the one within `coin` of it, else `p` added. Only
/// the body's side of `p` is kept: the tools are not in the imprint.
fn merged(points: &mut Vec<Point>, p: &Point, coin: f64) -> usize {
    if let Some(k) = points.iter().position(|q| q.at.distance(p.at) <= coin) {
        return k;
    }
    let mut p = p.clone();
    p.on[1].clear();
    if matches!(p.anchor, Some((Side::B, _))) {
        p.anchor = None;
    }
    points.push(p);
    points.len() - 1
}

/// The signed distance of a circle or an ellipse from the plane through `o` with unit
/// normal `n`, as `d(s) = c + p cos s + q sin s`: `(c, p, q)`; `None` for other kinds.
fn conic_terms(curve: &Curve, o: Point3, n: Vec3) -> Option<(f64, f64, f64)> {
    let (frame, rx, ry): (&Frame, f64, f64) = match curve {
        Curve::Circle(c) => (
            c.frame(),
            c.radius().mm(),
            c.radius().mm() * c.sense().sign(),
        ),
        Curve::Ellipse(e) => (
            e.frame(),
            e.semi_x().mm(),
            e.semi_y().mm() * e.sense().sign(),
        ),
        _ => return None,
    };
    Some((
        (frame.origin() - o).dot(n),
        rx * frame.x().as_vec().dot(n),
        ry * frame.y().as_vec().dot(n),
    ))
}

/// The range of the signed distance of `curve` over `t` from the plane through `o` with
/// normal `n` (times `n`'s length, where that is not 1): exact for a line, a circle and an
/// ellipse, `None` for other kinds.
pub(crate) fn distance_range(curve: &Curve, t: Extent1d, o: Point3, n: Vec3) -> Option<(f64, f64)> {
    let lin = |p: Point3| (p - o).dot(n);
    if let Curve::Line(_) = curve {
        let (a, b) = (lin(curve.point(t.min())), lin(curve.point(t.max())));
        return Some((a.min(b), a.max(b)));
    }
    // Extremes at s = atan2(q, p) + k pi.
    let (c, p, q) = conic_terms(curve, o, n)?;
    let d = |s: f64| c + p * scx_num::fmath::cos(s) + q * scx_num::fmath::sin(s);
    let mut lo = d(t.min()).min(d(t.max()));
    let mut hi = d(t.min()).max(d(t.max()));
    let s0 = scx_num::fmath::atan2(q, p);
    let pi = core::f64::consts::PI;
    let mut k = ((t.min() - s0) / pi).ceil();
    while s0 + k * pi <= t.max() {
        let v = d(s0 + k * pi);
        lo = lo.min(v);
        hi = hi.max(v);
        k += 1.0;
    }
    Some((lo, hi))
}

/// Where `curve` over `t` meets the plane through `o` with unit normal `n`, in closed
/// form: the parameters (a line's root of its affine distance; a conic's roots of
/// `c + p cos s + q sin s = 0`, `s = atan2(q, p) +- acos(-c / hypot(p, q))`).
/// `Meet::Along` when the curve lies in the plane; `None` for a kind with no closed form.
fn plane_roots(curve: &Curve, t: Extent1d, o: Point3, n: Vec3, coin: f64) -> Option<Meet<f64>> {
    let (lo, hi) = distance_range(curve, t, o, n)?;
    if lo >= -coin && hi <= coin {
        return Some(Meet::Along);
    }
    let mut out = Vec::new();
    if lo > coin || hi < -coin {
        return Some(Meet::At(out));
    }
    if let Curve::Line(_) = curve {
        let lin = |p: Point3| (p - o).dot(n);
        let (a, b) = (lin(curve.point(t.min())), lin(curve.point(t.max())));
        if a != b {
            let f = (a / (a - b)).clamp(0.0, 1.0);
            out.push(t.min() + (t.max() - t.min()) * f);
        }
        return Some(Meet::At(out));
    }
    let (c, p, q) = conic_terms(curve, o, n)?;
    let r = scx_num::fmath::hypot(p, q);
    if r > 0.0 {
        let s0 = scx_num::fmath::atan2(q, p);
        let w = scx_num::fmath::acos((-c / r).clamp(-1.0, 1.0));
        for s in [s0 + w, s0 - w] {
            let s = t.min() + (s - t.min()).rem_euclid(core::f64::consts::TAU);
            if s <= t.max() && out.iter().all(|&u: &f64| (u - s).abs() > f64::EPSILON) {
                out.push(s);
            }
        }
    }
    Some(Meet::At(out))
}

/// The plane of the tool face `c` came from, as its origin and unit normal.
fn tool_plane(held: &[Option<Held<'_>>], c: &Cut) -> Option<(Point3, Vec3)> {
    let Some(Some(h)) = held.get(c.tool) else {
        return None;
    };
    let face = h.get().face(c.tool_face)?;
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    let f = plane.frame();
    Some((f.origin(), f.z().as_vec()))
}

/// Whether `p` lies on the cut `d`, its ends included.
fn on_cut(d: &Cut, p: Point3, coin: f64) -> bool {
    let u = param(d, p).clamp(d.t.min(), d.t.max());
    [u, d.t.min(), d.t.max()]
        .iter()
        .any(|&s| d.curve.point(s).distance(p) <= coin)
}

/// Where a cut meets a plane or another cut.
enum Meet<T> {
    /// At these.
    At(Vec<T>),
    /// Along a stretch: the cut lies in the plane, or the cuts overlap.
    Along,
}

/// What the closed form says of where `c` and `d` cross: the points (each on both), from
/// one cut's curve against the other's tool plane, or `Meet::Along` when they share a
/// stretch; `None` when neither pairing has a closed form.
fn closed(held: &[Option<Held<'_>>], c: &Cut, d: &Cut, coin: f64) -> Option<Meet<Point3>> {
    for (x, y) in [(c, d), (d, c)] {
        let Some((o, n)) = tool_plane(held, y) else {
            continue;
        };
        let Some(roots) = plane_roots(&x.curve, x.t, o, n, coin) else {
            continue;
        };
        let Meet::At(roots) = roots else {
            // x lies in y's plane: on y's own curve, they overlap; else they do not meet.
            let mid = x.curve.point(0.5 * (x.t.min() + x.t.max()));
            return Some(if on_cut(y, mid, coin) {
                Meet::Along
            } else {
                Meet::At(Vec::new())
            });
        };
        return Some(Meet::At(
            roots
                .into_iter()
                .map(|s| x.curve.point(s))
                .filter(|&p| on_cut(y, p, coin))
                .collect(),
        ));
    }
    None
}

/// Whether `c` and `d`, found to share a stretch, are that stretch whole: the same ends
/// (or both a whole turn with none), and points along each lying on the other. Two
/// sections of one face lying in one tool's plane are pieces of one curve, the face's
/// section by that plane, so their ends and a point inside settle it.
fn same_stretch(c: &Cut, d: &Cut, coin: f64) -> bool {
    let ends = match (c.ends, d.ends) {
        (Some([a, b]), Some([x, y])) => (a == x && b == y) || (a == y && b == x),
        (None, None) => whole(c) && whole(d),
        _ => false,
    };
    ends && [(c, d), (d, c)].iter().all(|(x, y)| {
        [0.25, 0.5, 0.75].iter().all(|f| {
            let s = x.t.min() + (x.t.max() - x.t.min()) * f;
            on_cut(y, x.curve.point(s), coin)
        })
    })
}

/// Whether the cut runs a whole turn with no point on it.
fn whole(c: &Cut) -> bool {
    c.ends.is_none() && c.t.length() >= FULL_TURN
}

/// The cut in the face's plane, as atoms; `None` where it is not a line or a circle. A
/// whole turn is the circle, a point on it or not: its two ends are one point, and as an
/// arc between them, a rounding apart, it would be the hairline between.
fn atoms(c: &Cut, k: usize, frame: &Frame) -> Option<Vec<Atom>> {
    if !matches!(c.curve, Curve::Line(_) | Curve::Circle(_)) {
        return None;
    }
    let round = matches!(c.curve, Curve::Circle(_)) && c.t.length() >= FULL_TURN;
    let seg = segment(&c.curve, &c.t, round, frame);
    Some(Atom::split(seg, Which::A, k))
}

/// The parameter of `c`'s curve at `p`, inside its span's turn for a closed conic.
fn param(c: &Cut, p: Point3) -> f64 {
    let inv = c.curve.invert(p, None);
    let at = inv.map_or_else(|_| c.t.min(), |i| i.foot().at);
    if matches!(c.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
        c.t.min() + (at - c.t.min()).rem_euclid(core::f64::consts::TAU)
    } else {
        at
    }
}

/// The cuts, each cut again where another tool's cut crosses it on its face.
fn crossed(
    body: &Brep,
    held: &[Option<Held<'_>>],
    mut cuts: Vec<Cut>,
    points: &mut Vec<Point>,
    coin: f64,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Cut>, BooleanError> {
    let mut by_face: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (k, c) in cuts.iter().enumerate() {
        by_face.entry(c.face).or_default().push(k);
    }
    // Each cut's points inside it, by index into `points`.
    let mut marks: Vec<Vec<usize>> = vec![Vec::new(); cuts.len()];
    // Cuts on the same stretch as an earlier one: (kept, dropped).
    let mut twins: Vec<(usize, usize)> = Vec::new();
    let mut gone: BTreeSet<usize> = BTreeSet::new();
    for (&face, ks) in &by_face {
        let tools: BTreeSet<usize> = ks
            .iter()
            .filter_map(|&k| cuts.get(k))
            .map(|c| c.tool)
            .collect();
        if tools.len() < 2 {
            continue;
        }
        let view = body.face(face).ok_or_else(defect)?;
        let frame = match view.surface() {
            Surface::Plane(p) => Some(*p.frame()),
            _ => None,
        };
        for (x, &i) in ks.iter().enumerate() {
            for &j in ks.iter().skip(x + 1) {
                let (Some(c), Some(d)) = (cuts.get(i), cuts.get(j)) else {
                    return Err(defect());
                };
                if c.tool == d.tool || gone.contains(&i) || gone.contains(&j) {
                    continue;
                }
                budget.charge(1)?;
                let pair = [c.tool.min(d.tool), c.tool.max(d.tool)];
                let overlap = || refused(SplitRefusal::ToolsOverlap { tools: pair, face });
                if let (Some(_), Curve::Circle(a), Curve::Circle(b)) = (frame, &c.curve, &d.curve)
                    && let Some(p) = touch(a, b, cx.doc.resolution().zone().mm())
                    && on_cut(c, p, coin)
                    && on_cut(d, p, coin)
                {
                    return Err(unsupported(SplitUnsupported::Touching {
                        tools: pair,
                        face,
                    }));
                }
                let meet =
                    match closed(held, c, d, coin) {
                        Some(m) => m,
                        None => planar_meets(c, i, d, j, frame.as_ref(), budget, cx)?.ok_or_else(
                            || unsupported(SplitUnsupported::Crossing { tools: pair, face }),
                        )?,
                    };
                let Meet::At(at) = meet else {
                    if same_stretch(c, d, coin) {
                        twins.push((i, j));
                        gone.insert(j);
                        continue;
                    }
                    return Err(overlap());
                };
                for p3 in at {
                    let k = if let Some(k) = points.iter().position(|q| q.at.distance(p3) <= coin) {
                        k
                    } else {
                        let foot = face_foot(view, Side::A, p3, budget, cx.stop)?;
                        points.push(Point {
                            at: p3,
                            anchor: None,
                            gap: 0.0,
                            on: [vec![On::Face { face, uv: foot.uv }], Vec::new()],
                            tangent: false,
                        });
                        points.len() - 1
                    };
                    for (n, cut) in [(i, c), (j, d)] {
                        let own = cut.ends.is_some_and(|e| e.contains(&k));
                        if let Some(m) = marks.get_mut(n)
                            && !own
                            && !m.contains(&k)
                        {
                            m.push(k);
                        }
                    }
                }
            }
        }
    }
    // Each dropped twin's tools go to the cut kept in its place.
    for &(keep, drop) in &twins {
        let d = cuts.get(drop).ok_or_else(defect)?;
        let mut more = vec![(d.tool, d.tool_face)];
        more.extend(d.also.iter().copied());
        cuts.get_mut(keep).ok_or_else(defect)?.also.extend(more);
    }
    // Each cut at its marks.
    let mut out = Vec::with_capacity(cuts.len());
    for (n, (c, ms)) in cuts.into_iter().zip(marks).enumerate() {
        if gone.contains(&n) {
            continue;
        }
        if ms.is_empty() {
            out.push(c);
            continue;
        }
        let mut at: Vec<(f64, usize)> = Vec::with_capacity(ms.len());
        for k in ms {
            let p = points.get(k).ok_or_else(defect)?;
            at.push((param(&c, p.at), k));
        }
        at.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
        let piece = |a: f64, b: f64, ends: [usize; 2]| -> Result<Cut, BooleanError> {
            Ok(Cut {
                t: Extent1d::new(a, b).ok_or_else(defect)?,
                ends: Some(ends),
                ..c.clone()
            })
        };
        if let Some([s, e]) = c.ends {
            let mut from = (c.t.min(), s);
            for &(t, k) in &at {
                if t <= c.t.min() || t >= c.t.max() {
                    continue;
                }
                out.push(piece(from.0, t, [from.1, k])?);
                from = (t, k);
            }
            out.push(piece(from.0, c.t.max(), [from.1, e])?);
        } else {
            // A closed cut: the marks part it into arcs, the last wrapping round.
            let (Some(&first), Some(&last)) = (at.first(), at.last()) else {
                return Err(defect());
            };
            for w in at.windows(2) {
                if let [(ta, ka), (tb, kb)] = *w {
                    out.push(piece(ta, tb, [ka, kb])?);
                }
            }
            out.push(piece(
                last.0,
                first.0 + core::f64::consts::TAU,
                [last.1, first.1],
            )?);
        }
    }
    Ok(out)
}

/// Where `c` and `d` cross on a planar face by the planar crossings of their atoms (each
/// meet settled onto an atom end within the resolution, and each atom end within the
/// resolution of the other cut): the points, or `Meet::Along` when they overlap; `None`
/// off a planar face or for a curve with no atom.
fn planar_meets(
    c: &Cut,
    i: usize,
    d: &Cut,
    j: usize,
    frame: Option<&Frame>,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<Meet<Point3>>, BooleanError> {
    let res = cx.doc.resolution();
    let Some(frame) = frame else {
        return Ok(None);
    };
    let (Some(pa), Some(qa)) = (atoms(c, i, frame), atoms(d, j, frame)) else {
        return Ok(None);
    };
    let mut at = Vec::new();
    for p in &pa {
        for q in &qa {
            if p.bbox().apart(&q.bbox(), res.zone().mm()) {
                continue;
            }
            let found =
                crossings(p.conic(), q.conic(), res, budget, cx.stop).map_err(|e| match e {
                    CrossError::Exhausted(x) => BooleanError::of_budget(x),
                    CrossError::Stopped(_) => BooleanError::Cancelled,
                    _ => BooleanError::Unsupported(BooleanUnsupported::PlanarUndecided),
                })?;
            if !found.overlaps.is_empty() {
                return Ok(Some(Meet::Along));
            }
            // As the planar Boolean places them (81 §11): a meet a rounding before an end is
            // that end, and an end on the other cut a rounding short of it cuts it there.
            let zone = res.zone().mm();
            let meets = found.meets.iter().map(|m| p.settle(q, m.at, zone));
            at.extend(meets.chain(p.ends_on(q, zone)).map(|pt| place(frame, pt)));
        }
    }
    Ok(Some(Meet::At(at)))
}

/// Whether the point lies inside a face only: no vertex or edge of the body through it.
fn inside_only(p: &Point) -> bool {
    p.on[0].iter().all(|o| matches!(o, On::Face { .. }))
}

/// The cuts with every one that ends inside its face, reached by no other cut there,
/// dropped until none is left; and the first dropped, by tool then face.
fn pruned(mut cuts: Vec<Cut>, points: &[Point]) -> (Vec<Cut>, Option<(usize, FaceId)>) {
    let mut short: Option<(usize, FaceId)> = None;
    loop {
        let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
        for c in &cuts {
            for e in c.ends.into_iter().flatten() {
                *degree.entry(e).or_default() += 1;
            }
        }
        let hangs = |c: &Cut| {
            c.ends.into_iter().flatten().any(|e| {
                points.get(e).is_some_and(inside_only) && degree.get(&e).copied().unwrap_or(0) < 2
            })
        };
        let before = cuts.len();
        let mut kept = Vec::with_capacity(before);
        for c in cuts {
            if hangs(&c) {
                let at = (c.tool, c.face);
                short = Some(short.map_or(at, |s| s.min(at)));
            } else {
                kept.push(c);
            }
        }
        cuts = kept;
        if cuts.len() == before {
            return (cuts, short);
        }
    }
}

/// The points the cuts use, in their order, and the cuts' ends renumbered to them.
fn compact(points: Vec<Point>, mut cuts: Vec<Cut>) -> (Vec<Point>, Vec<Cut>) {
    let used: BTreeSet<usize> = cuts
        .iter()
        .flat_map(|c| c.ends.into_iter().flatten())
        .collect();
    let new: BTreeMap<usize, usize> = used.iter().enumerate().map(|(n, &o)| (o, n)).collect();
    let kept = points
        .into_iter()
        .enumerate()
        .filter(|(i, _)| used.contains(i))
        .map(|(_, p)| p)
        .collect();
    for c in &mut cuts {
        if let Some(ends) = c.ends.as_mut() {
            for e in ends {
                *e = new.get(e).copied().unwrap_or(*e);
            }
        }
    }
    (kept, cuts)
}
