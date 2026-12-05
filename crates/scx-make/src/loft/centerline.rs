// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09:
// `solidcore-sweep/src/sweep/loft_rails/centerline.rs` (`centerline_crossings`, `frames`,
// `straightened`, `loft_centerline`; #24503).
// Upstream record (verbatim from there): Upstream: none (not in SMLib). A sweep as a skin
// through placed sections is Piegl and Tiller, *The NURBS Book*, 2nd ed., section 10.4; the
// frame is the path's rotation-minimizing frame of [`crate::sweep::stations`] (Wang, Juettler,
// Zheng and Liu, *Computation of rotation minimizing frames*, ACM TOG 27, 2008, 2), in closed
// form on lines and arcs.
// Changes: the sections are matched as the plain loft's ([`Plan`]) in their straightened pose,
// so sections of any segments pair, not only curves that pair as given; the plain loft between
// them is the plain loft's skin there, read in each station's frame; a section's middle is
// the centroid of the area its loop bounds (the plain loft's), not of its curves' length; a
// point is on a plane within the resolution's zone, the rule by which the centerline's pieces
// meet; the skin's parameters are the plain loft's chord lengths; the body is always a solid.
// Errors are typed.

//! [`loft_centerline`]: a loft that follows a centerline. Between its sections are stations,
//! each the plain loft there carried along the centerline by its rotation-minimising frame,
//! and the skin goes through sections and stations.
//!
//! **The construction.** The centerline is a [`Path`] of lines and arcs meeting tangent. Each
//! section's plane meets it ([`Path::plane_crossings`]) at a fraction `u_i` of its arc length:
//! where the plane meets it more than once (the two ends of a U bend lie in one plane), at
//! the crossing nearest the section's middle ([`centerline_crossings`]). The fractions run one
//! way from the first section to the last. At a fraction `u` the path has its point `C(u)` and
//! the rotation `R(u)` its rotation-minimising frame has turned through since the start
//! ([`frames`]). Section `i` is moved to its **straightened** pose `X -> P + T s_i + R(u_i)^T
//! (X - C(u_i))` ([`straightened`]), `P` and `T` the path's start and unit tangent there and
//! `s_i = u_i L` the arc length to its crossing: where it would lie were the centerline pulled
//! straight. There the sections stand one after another along `T`, as a plain loft's do, and
//! are matched and skinned as the plain loft ([`loft`](super::loft)) at the parameters
//! `(u_i - u_0) / (u_n - u_0)`, of degree `min(3, sections - 1)`. The station at `u` is that
//! skin's row there put back by `X -> C(u) + R(u) (X - P - T L u)`. So:
//! - at a section the station is the section itself: the sections and the caps stay as given;
//! - where the sections are square to the centerline every station is too; a section that
//!   leans keeps its lean in its own frame, and the lean goes over into the next one's;
//! - along a straight centerline `R` is the identity and `C` is linear: the plain loft.
//!
//! Each map is rigid, and a rigid move of a rational curve moves its control points and keeps
//! its weights, so every station is an exact curve.
//!
//! **Where the stations go.** Each span between two sections gets as many stations as the
//! sweep's convention puts on that stretch of the path ([`fractions`]: one per degree of the
//! tangent's turn, at least 16 on the whole path), at least one, evenly between the sections.
//! The skin is the cubic interpolation through sections and stations at their chord lengths;
//! its distance from the stations' law between them is not certified (as for a sweep's skin).
//!
//! **Refused**, naming why: fewer than two sections; a centerline with a corner
//! ([`LoftRefusal::CenterlineCorner`]) or a helix piece ([`FrameError::HelixCrossing`]); a
//! section's plane the centerline does not meet ([`LoftRefusal::CenterlineMissesPlane`]), or
//! meets at two crossings as near the section's middle as each other
//! ([`LoftRefusal::CenterlineTie`]); crossings that do not run one way
//! ([`LoftRefusal::CenterlineOrder`]); the plain loft's refusals for the straightened sections.
//!
//! [`FrameError::HelixCrossing`]: crate::FrameError::HelixCrossing

use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::build::{Loft, LoftCertificate, LoftFaces, Plan};
use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::section::{Section, middle};
use super::slab::skinned;
use crate::Made;
use crate::error::{Defect, MakeError};
use crate::frames::{Path, Station, Stop, frames};
use crate::sweep::{PathFrame, Shape, fractions};

/// A section's plane and its middle, a point of the plane: where the plane meets the
/// centerline more than once, the section is at the crossing nearest its middle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CenterlinePlane {
    /// The plane and its coordinates.
    pub frame: Frame,
    /// The section's middle.
    pub middle: Point3,
}

/// The fraction of `centerline`'s arc length at which each of `planes` (in the sections'
/// order: a section's middle and its plane's normal) meets it; a plane met more than once at
/// the crossing nearest the middle.
///
/// The work is one [`Path::plane_crossings`] per plane, and one station per crossing where a
/// plane is met more than once.
///
/// # Errors
///
/// [`MakeError::Loft`] refused for a centerline with a corner, a plane it does not meet or
/// meets at two crossings as near the middle as each other (within `res`'s zone), and
/// crossings that do not run one way; [`MakeError::Refused`] with the path's
/// [`FrameError`](crate::FrameError) for a helix piece or a piece in a plane.
pub fn centerline_crossings(
    centerline: &Path,
    planes: &[(Point3, UnitVec3)],
    res: Resolution,
) -> Result<Vec<f64>, MakeError> {
    if let Some(c) = centerline.corners().next() {
        return Err(refused(LoftRefusal::CenterlineCorner {
            fraction: c.fraction,
        }));
    }
    let mut out = Vec::with_capacity(planes.len());
    for (section, &(middle, normal)) in planes.iter().enumerate() {
        let met = centerline.plane_crossings(middle, normal.as_vec(), res)?;
        if let [u] = *met.as_slice() {
            out.push(u);
            continue;
        }
        if met.is_empty() {
            return Err(refused(LoftRefusal::CenterlineMissesPlane { section }));
        }
        // the crossing nearest the section's middle, and the next nearest
        let mut by_distance: Vec<(f64, f64)> = at(centerline, &met)?
            .iter()
            .zip(&met)
            .map(|(s, &u)| (s.at.distance(middle), u))
            .collect();
        by_distance.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (Some(&(nearest, u)), Some(&(next, _))) = (by_distance.first(), by_distance.get(1))
        else {
            return Err(refused(LoftRefusal::CenterlineMissesPlane { section }));
        };
        if next - nearest <= res.zone().mm() {
            return Err(refused(LoftRefusal::CenterlineTie { section }));
        }
        out.push(u);
    }
    let rising = out.windows(2).all(|w| matches!(*w, [a, b] if a < b));
    let falling = out.windows(2).all(|w| matches!(*w, [a, b] if a > b));
    if !rising && !falling {
        return Err(refused(LoftRefusal::CenterlineOrder));
    }
    Ok(out)
}

/// `planes` as they would lie were `centerline` pulled straight (the [module](self)'s map), each
/// with its middle moved with it.
///
/// # Errors
///
/// As [`centerline_crossings`].
pub fn straightened(
    centerline: &Path,
    planes: &[CenterlinePlane],
    res: Resolution,
) -> Result<Vec<CenterlinePlane>, MakeError> {
    let given: Vec<(Point3, UnitVec3)> = planes.iter().map(|p| (p.middle, p.frame.z())).collect();
    let crossings = centerline_crossings(centerline, &given, res)?;
    let line = Line::of(centerline)?;
    let stations = at(centerline, &crossings)?;
    planes
        .iter()
        .zip(&crossings)
        .zip(&stations)
        .map(|((p, &u), s)| {
            let back = s.turn.inverse();
            let moved = |x: Point3| line.at(u) + back.apply(x - s.at);
            let frame = Frame::from_axes(
                moved(p.frame.origin()),
                back.apply(*p.frame.x()),
                back.apply(*p.frame.z()),
            )
            .map_err(|_| MakeError::Defect(Defect::PlaneFrame))?;
            Ok(CenterlinePlane {
                frame,
                middle: moved(p.middle),
            })
        })
        .collect()
}

/// The solid lofted through `sections` (two or more, in order) that follows `centerline`, its
/// skin cubic through the sections and the stations between them (the [module](self)'s
/// construction).
///
/// The work is the plain loft's on the straightened sections, one station per degree the
/// centerline's tangent turns (at least one per span), and the skin through every wire.
///
/// # Errors
///
/// [`MakeError::Loft`] for the refusals the [module](self) names and the plain loft's own;
/// [`MakeError::Refused`] with the path's [`FrameError`](crate::FrameError) for a helix piece
/// or a piece lying in a section's plane.
pub fn loft_centerline(
    sections: &[Section],
    centerline: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mut budget = cx.budget();
    let made = loft_centerline_within(sections, centerline, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// The open sheet [`loft_centerline`] closes into its solid: the same walls through `sections`
/// along `centerline`, with no caps (the pin's `loft_centerline` without `cap`). The faces are
/// the walls; `start` and `end` are `None`.
///
/// # Errors
///
/// As [`loft_centerline`].
pub fn loft_centerline_sheet(
    sections: &[Section],
    centerline: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<LoftFaces>, MakeError> {
    let mut budget = cx.budget();
    let made = skin_along(sections, centerline, cx, &mut budget).and_then(|s| {
        let (body, walls) = s.plan.sheet(*cx.doc, &s.surface)?;
        Ok(Made {
            body,
            faces: LoftFaces {
                start: None,
                end: None,
                walls,
                certificate: s.certificate,
            },
        })
    });
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_centerline`] under the caller's `budget`.
fn loft_centerline_within(
    sections: &[Section],
    centerline: &Path,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftFaces>, MakeError> {
    let s = skin_along(sections, centerline, cx, budget)?;
    let (body, faces) = s.plan.body(*cx.doc, &s.surface)?;
    Ok(Made {
        body,
        faces: LoftFaces {
            start: faces.start,
            end: faces.end,
            walls: faces.walls,
            certificate: s.certificate,
        },
    })
}

/// The plan and skin of a loft through `sections` along `centerline` (the [module](self)'s
/// construction), its caps' planes back where the sections were given.
fn skin_along(
    sections: &[Section],
    centerline: &Path,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Skin, MakeError> {
    let doc = *cx.doc;
    let stop = cx.stop;
    let res = doc.resolution();
    let zone = res.zone().mm();
    if sections.len() < 2 {
        return Err(refused(LoftRefusal::TooFewSections {
            count: sections.len(),
        }));
    }
    let planes: Vec<CenterlinePlane> = sections
        .iter()
        .enumerate()
        .map(|(k, s)| {
            Ok(CenterlinePlane {
                frame: s.frame,
                middle: middle(k, s, zone)?,
            })
        })
        .collect::<Result<_, LoftError>>()?;
    let moved = straightened(centerline, &planes, res)?;
    let given: Vec<(Point3, UnitVec3)> = planes.iter().map(|p| (p.middle, p.frame.z())).collect();
    let crossings = centerline_crossings(centerline, &given, res)?;
    let (Some(&first), Some(&last)) = (crossings.first(), crossings.last()) else {
        return Err(LoftError::Defect(LoftDefect::Matching).into());
    };
    let straight: Vec<Section> = sections
        .iter()
        .zip(&moved)
        .map(|(s, m)| Section {
            frame: m.frame,
            ..s.clone()
        })
        .collect();
    let mut plan = Plan::new(&straight, &Loft::new(), &[], doc, budget, stop)?;
    let along: Vec<f64> = crossings
        .iter()
        .map(|u| (u - first) / (last - first))
        .collect();
    let plain = plan.skin(&plan.curves, &along)?;
    // the stations' fractions, span by span: as many as the sweep's convention puts there
    let dense = fractions(centerline, &PathFrame::Shaped(Shape::PLAIN), &doc)?;
    let line = Line::of(centerline)?;
    let section_at = at(centerline, &crossings)?;
    // the wires in order: each section back where it was given, then its span's stations
    let mut wires: Vec<NurbsCurve<3>> = Vec::new();
    for (i, (&a, s)) in crossings.iter().zip(&section_at).enumerate() {
        stop.check()?;
        let section = plan
            .curves
            .curve(i)
            .ok_or(LoftError::Defect(LoftDefect::Matching))?;
        wires.push(placed(&section, |x| s.at + s.turn.apply(x - line.at(a)))?);
        let Some(&b) = crossings.get(i + 1) else {
            break;
        };
        let (lo, hi) = (a.min(b), a.max(b));
        let n = dense.iter().filter(|&&g| lo < g && g < hi).count().max(1);
        let us: Vec<f64> = (1..=n)
            .map(|j| a + (b - a) * (j as f64 / (n + 1) as f64))
            .collect();
        for (&u, s) in us.iter().zip(at(centerline, &us)?) {
            let row = plain
                .surface
                .iso(ParamAxis::V, (u - first) / (last - first))
                .map_err(LoftError::from)?;
            wires.push(placed(&row, |x| s.at + s.turn.apply(x - line.at(u)))?);
        }
    }
    // the caps' planes back where they were given
    for ((p, s), &u) in plan.placed.iter_mut().zip(&section_at).zip(&crossings) {
        p.origin = s.at + s.turn.apply(p.origin - line.at(u));
        p.a = s.turn.apply(p.a);
        p.s = s.turn.apply(p.s);
        p.n = s.turn.apply(p.n);
    }
    let compatible = CompatibleCurves::from_curves(&wires).map_err(LoftError::from)?;
    let (_, skin) = skinned(&compatible, None, true, zone, |v| plan.skin(&compatible, v))?;
    Ok(Skin {
        plan,
        surface: skin.surface,
        certificate: LoftCertificate {
            through: skin.through,
            wires: wires.len(),
            spans: Vec::new(),
            raised: Vec::new(),
        },
    })
}

/// A centerline loft's plan with its caps' planes back where they were given, its skin and
/// what is proved of it.
struct Skin {
    plan: Plan,
    surface: NurbsSurface<3>,
    certificate: LoftCertificate,
}

/// The centerline pulled straight: its start `P` and unit tangent `T` there, and its length.
struct Line {
    start: Point3,
    tangent: Vec3,
    length: f64,
}

impl Line {
    fn of(path: &Path) -> Result<Self, MakeError> {
        let s = frames(path, &[Stop::At(0.0)])?;
        let s = s.first().ok_or(LoftError::Defect(LoftDefect::Matching))?;
        Ok(Self {
            start: s.at,
            tangent: s.tangent.as_vec(),
            length: path.length(),
        })
    }

    /// The point at the fraction `u` of the length.
    fn at(&self, u: f64) -> Point3 {
        self.start + self.tangent * (u * self.length)
    }
}

/// The centerline's stations at the fractions `us`.
fn at(path: &Path, us: &[f64]) -> Result<Vec<Station>, MakeError> {
    let stops: Vec<Stop> = us.iter().map(|&u| Stop::At(u)).collect();
    Ok(frames(path, &stops)?)
}

/// `c` with every control point moved by `to`, its weights kept.
fn placed(c: &NurbsCurve<3>, to: impl Fn(Point3) -> Point3) -> Result<NurbsCurve<3>, LoftError> {
    super::runs::moved(c, |k| {
        c.points()
            .get(k)
            .map(|&p| to(Point3::new(p[0], p[1], p[2])))
    })
}

fn refused(r: LoftRefusal) -> MakeError {
    LoftError::Refused(r).into()
}
