// Written for solidcorex. Apache-2.0.
//! [`sweep_point_path`]: a planar region swept along a [`PointPath`], free-form spans included
//! (research 88 `PT41c`; the pin's `point_path::sweep_point_path_with`).
//!
//! A path of lines and arcs only is `scx_make::sweep` along [`PointPath::path`], exact. A path
//! with a free-form span (a drawn spline's Catmull-Rom spans, an edge's ellipse or NURBS spans)
//! has no closed form of its frame (`scx_surface::frames`), and goes the pin's way: the pin
//! joins the path into one B-spline and hands it to SMLib's curve sweep
//! (`nurbs::srf_adv::create_sweep_scale`), which samples the path, carries a frame from sample
//! to sample, places the profile at stations and skins the sections. Here:
//!
//! - **The frame** is the path's rotation-minimising frame integrated by double reflection
//!   (Wang, Juettler, Zheng and Liu, ACM TOG 27, 2008; the rule `scx_surface::frames` uses in
//!   closed form) over [`SUBSTEPS`] steps between stations, starting from the profile plane's
//!   own axes.
//! - **The stations** are `scx_make::fractions`' convention: one per degree of the tangent's
//!   turn plus the twist, between `MIN_SKIN_STATIONS` and `MAX_SKIN_STATIONS`, evenly in arc
//!   length, every joint of the path included. Each is placed by the sweep's own shape laws
//!   (`scx_make::placement_at`: orientation, twist, end scale).
//! - **The walls** of an open path with no corner are the loft through the placed sections
//!   (`scx_make::loft::loft`), whose certificate bounds the skin's distance from each
//!   section; the holes of the region are lofted the same way and subtracted in one Boolean
//!   each.
//! - **A closed path** (its end within the zone of its start; the pin's `ends_meet` and
//!   `sweep_ends_coincide`) closes smoothly or on a corner (below). Its last section must
//!   come back onto its first: the frame carried round a path that does not lie in a plane
//!   comes back turned about the tangent, and that turn is spread evenly over the path
//!   before the laws place the profile
//!   (`scx_surface::frames::spread_closing`, the pin's `create_b_vectors_closing`, #18117).
//!   A twist or end scale law that leaves the profile off itself by more than the zone is
//!   `Refusal::ClosedTurned` (the pin has no such law here; its stitch would leave those ends
//!   free). The last section is then the first one, each loop's tube the
//!   sheet lofted round through them (`scx_make::loft::loft_sheet`, which closes a sheet whose
//!   last section is its first) and stitched into a solid as below, with no caps.
//! - **A corner** is a joint the exact sweep's rule reads as one
//!   (`scx_make::is_smooth_joint` for the profile's reach at its largest scale): the walls
//!   meet on the corner's mitre, as along lines and arcs (`scx_make::placement_at_corner`,
//!   the section half turned and stretched by `Corner::stretch` onto the bisecting plane, a
//!   circle becoming an ellipse). The path is cut into runs at its corners, each lofted as a
//!   sheet from mitre to mitre (`loft_sheet`). The mitre moves each profile point along the
//!   path from the square section at the corner, by an amount affine in the point (at most
//!   the scaled reach times `tan(angle / 2)`); the square stations within [`RAMP`] times
//!   that of the corner are slid the same way, less the farther they are, so each row of the
//!   skin reaches the mitre at an even pace (on a straight run the slid sections stay on the
//!   walls). A run shorter than its two ends' slides would fold and is
//!   `Refusal::MitresMeet`; a run shorter than their ramps ramps over less. The runs share their mitre
//!   sections, so their sheets' edges are one, and every loop's sheets, with the open path's
//!   two end caps (`scx_make::sheet`), are stitched into one solid (`scx_stitch::stitch`, the
//!   pin's `stitch_faces`). The pin does not mitre here: its curve sweep skins the one
//!   B-spline through the corner, rounding it (a departure, 04 12-05). A closed path that
//!   closes on a corner has its frame turned at the end onto the start's tangent and that
//!   closed as a smooth one's is; its first run starts on the closing mitre, its last ends
//!   there, and the profile placed by the laws must come back onto itself across it
//!   (`Refusal::ClosedTurned`).
//!
//! - **Guide rails** (`scx_make::PathFrame::Railed`) place the profile at the stations as the
//!   exact sweep's law does (`scx_make::RailGuide`, the pin's `controlled_stations`): the
//!   station's plane square to the path meets each rail once, and the profile follows and is
//!   sized by the line across to the rail, or between the two. They take this route along lines
//!   and arcs as well (the exact sweep has no walls for rails), with at least a rail's control
//!   points less one stations. A rail that only stretches the profile across
//!   (`RailFit::Stretch`) makes its sections affine images of it, not similar ones: each
//!   section is the profile carried into a frame on it by that map, its arcs ellipse arcs, and
//!   a whole circle is cut in halves at its seam and the opposite point in every section, so
//!   the loft pairs the halves. Rails along a path with a corner are
//!   `Unsupported::RailsAtCorner`, as along lines and arcs.
//!
//! The answer is [`Basis::Sampled`] with [`Owed::PathSkin`]: nothing bounds the integrated
//! frame's drift or the skin between stations (the pin's sweep returns no bound either).
//!
//! | pin | here |
//! |---|---|
//! | `point_path::sweep_point_path_with`, `sweep_path::smlib_sweep_points` | [`sweep_point_path`] (1 to 1000 segments) |
//! | `build::sweep_with` -> `smlib_sweep` -> `smlib_sweeps::sweep` along lines and arcs | `scx_make::sweep` (exact) |
//! | `smlib_sweeps::sweep` along a free-form path: `Brep::sweep_placed` -> `sweep::joined`, `create_curve_sweep_with_placements`, `prepare_curve_sweep`, `create_sweep_scale` | the free-form route above, Sampled [`Owed::PathSkin`] |
//! | the curve sweep's closed-path stitch (`curve_swept`'s `stitch_faces`, `sweep_ends_coincide`, `path_leaves_its_start`) | the closed route above |
//! | a corner between free-form runs (`smooth_runs`, `cornered`; `create_sweep_scale` skins through it) | the mitred runs above (a departure), a closed path's closing corner too |
//! | `prepare_curve_sweep` with `profile_at_path_start` (the profile kept where it lies, #1450) | the plane moved onto the path's start in itself, the region with it (`re_origin`); a start off the profile's plane, or a plane not square to it, `Refusal::Placement` (the pin carries such a profile rigidly; a departure) |
//! | `profile_motions` (the fork's `pOptPlacements`) | [`PathSwept::placed`] |
//! | `sweep_end_curves` (cap curves as the side faces' iso curves at the ends) | the open path's caps are the end sections themselves: `loft`'s, or `scx_make::sheet` of the end section stitched on |
//! | guide rails (`smlib_sweeps::sweep_controlled`, `sweep_path::controlled_stations`) | the rails route above, Sampled [`Owed::PathSkin`]; at a corner `Unsupported::RailsAtCorner` (the pin's `run_rails` cuts rails turning with the path there) |

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_curve::{Circle, Curve, CurveError, Line};
use scx_make::loft::{Leave, Loft, Section, loft, loft_sheet};
use scx_make::{
    G1_TANGENTS, MAX_SKIN_STATIONS, MIN_SKIN_STATIONS, Made, MakeError, PatchSide, PathFrame,
    Placement, RailFit, RailGuide, Refusal, Shape, Station, Stop, Unsupported, corner_turn,
    is_smooth_joint, placement_at, placement_at_corner, profile_reach, sheet,
};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_planar::{PlanarError, Region, Segment};
use scx_stitch::{StitchError, Want, stitch};
use scx_surface::frames::{CurveStation, frame_rotation, reflect, spread_closing};

use crate::error::Caused;
use crate::point_path::{PathCause, PointPath};
use crate::space_path::PathSeg;

/// The most segments a swept path has (the pin's).
pub const MAX_PATH_SEGMENTS: usize = 1000;
/// Double-reflection steps between neighbouring stations.
pub const SUBSTEPS: usize = 8;
/// How far past its own slide a mitre's ramp reaches (module docs): over twice the slide,
/// every row of the skin runs at between half and one and a half times the path's speed, so
/// none turns back.
const RAMP: f64 = 2.0;
/// Samples of a free-form span's tangent for its turn (the station count).
const TURN_SAMPLES: usize = 64;
/// The degree of a closed path's tube across its sections (the solid loft's, `loft`'s
/// `MAX_DEGREE`).
const ROUND_DEGREE: usize = 3;

/// Why [`sweep_point_path`] made nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PathSweepCause {
    /// The path did not convert ([`PointPath::segs`], [`PointPath::path`]).
    Path(PathCause),
    /// The path has this many segments: none, or more than [`MAX_PATH_SEGMENTS`].
    Segments(usize),
    /// A profile segment other than a line, arc or circle with an end scale.
    Segment,
    /// A station's placement gives no frame (axes not finite or degenerate).
    Station,
    /// The constructor's own refusal (the placement, the laws, the loft).
    Make(MakeError),
    /// Subtracting a hole's sweep failed.
    Boolean(BooleanError),
    /// Stitching a closed or cornered path's sheets into a solid failed.
    Stitch(StitchError),
    /// An open cornered path's end cap, the region carried by the end section's map, the
    /// region with its circles cut in halves for rails that stretch it, or the region moved
    /// onto the path's start in its plane, is not a region at the resolution.
    Cap(PlanarError),
}

impl Caused for PathSweepCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Path(c) => c.kind(),
            Self::Segments(_) => ErrorKind::Refused,
            Self::Segment => ErrorKind::Unsupported,
            Self::Station => ErrorKind::Defect,
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
            Self::Cap(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Path(c) => c.name(),
            Self::Segments(_) => "segments",
            Self::Segment => "segment",
            Self::Station => "station",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Stitch(e) => e.name(),
            Self::Cap(e) => e.name(),
        }
    }
}

impl From<PathCause> for PathSweepCause {
    fn from(e: PathCause) -> Self {
        Self::Path(e)
    }
}

impl From<MakeError> for PathSweepCause {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}

/// What [`sweep_point_path`] made, besides the body.
#[derive(Debug, Clone, PartialEq)]
pub struct PathSwept {
    /// `Some(Basis::Sampled { owed: Owed::PathSkin })` for a free-form path; `None` for one of
    /// lines and arcs (exact).
    pub basis: Option<Basis>,
    /// The stations the sections were placed at (0 for the exact sweep).
    pub stations: usize,
    /// Where the profile, as given, was placed at the path's start, at [`PathSwept::middle`]
    /// and at its end ([`Placement::place`], `from` the path's start): the laws' placements,
    /// exact along lines and arcs, on the integrated frame along a free-form path (the pin's
    /// `profile_motions`, the SolidCraft fork's placements of the curve sweep, #1450). At a
    /// corner the square section's, before the mitre.
    pub placed: [Placement; 3],
    /// The fraction of the path's arc length of the middle placement: one half along lines
    /// and arcs, the station nearest it along a free-form path.
    pub middle: f64,
}

/// The planar `region` of `plane` swept along `path` by `frame` (module docs). `plane`'s
/// origin is the path's start, or the path's start lies on it (the region is then moved in
/// its plane so that it is, every point of the profile where it was: the pin's
/// `profile_at_path_start`); for a perpendicular or direction orientation its z axis is the
/// start's tangent. [`PathSwept::placed`] reports where the profile went.
///
/// # Errors
///
/// [`PathSweepCause::Path`] for a path that does not convert, [`PathSweepCause::Segments`]
/// for none or more than [`MAX_PATH_SEGMENTS`]; along lines and arcs by shape laws,
/// `scx_make::sweep`'s refusals as [`PathSweepCause::Make`]; along a free-form path or by
/// rails, `Refusal::MitresMeet`, `Refusal::Placement` and the laws' or the rails' refusals
/// (`scx_make::placement_at`, `scx_make::RailGuide`), `Unsupported::RailsAtCorner` for rails
/// along a path with a corner, [`PathSweepCause::Segment`], the loft's refusals, and
/// [`PathSweepCause::Boolean`] for a hole; along a closed or cornered one or by rails,
/// `Refusal::ClosedTurned`, [`PathSweepCause::Stitch`] and [`PathSweepCause::Cap`] too.
pub fn sweep_point_path(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    let doc = *cx.doc;
    let segs = path.segs()?;
    if segs.is_empty() || segs.len() > MAX_PATH_SEGMENTS {
        return Err(PathSweepCause::Segments(segs.len()));
    }
    let res = doc.resolution();
    let zone = res.zone().mm();
    let on_start;
    let (region, plane) = match segs.first().map(PathSeg::start) {
        Some(s) => match re_origin(region, plane, s, zone)? {
            Some(moved) => {
                on_start = moved;
                (&on_start.0, &on_start.1)
            }
            None => (region, plane),
        },
        None => (region, plane),
    };
    let free = segs.iter().any(|s| matches!(s, PathSeg::Bezier(_)));
    if let (false, PathFrame::Shaped(_)) = (free, frame) {
        let p = scx_make::sweep_path(&path.pieces()?, region, res).map_err(PathCause::from)?;
        let made = scx_make::sweep(region, plane, &p, frame, cx)?;
        let stops = [Stop::At(0.0), Stop::At(0.5), Stop::At(1.0)];
        let [a, b, c] = *scx_make::placements(&p, plane.z(), frame, &stops, &doc)?.as_slice()
        else {
            return Err(PathSweepCause::Station);
        };
        return Ok(Made {
            body: made.body,
            faces: PathSwept {
                basis: None,
                stations: 0,
                placed: [a, b, c],
                middle: 0.5,
            },
        });
    }
    let reach = profile_reach(region);
    let start = segs
        .first()
        .and_then(|s| Some((s.start(), s.tangents()?.0.normalized()?)))
        .ok_or(PathCause::Interval)?;
    let (laws, most) = match frame {
        PathFrame::Shaped(shape) => (Laws::Shaped(shape), shape.end_scale.max(1.0)),
        PathFrame::Railed { rails, fit } => {
            (Laws::Railed(RailGuide::new(rails, *fit, start, zone)?), 1.0)
        }
    };
    let walk = Walk::new(&segs, res, reach * most)?;
    if matches!(laws, Laws::Railed(_)) && !walk.corners.is_empty() {
        return Err(MakeError::Unsupported(Unsupported::RailsAtCorner).into());
    }
    // a circle stretched across is an ellipse, which a section holds as two halves: every
    // section's circle is cut there, so the loft pairs them
    let halved;
    let region = match &laws {
        Laws::Railed(guide) if guide.fit() == RailFit::Stretch => {
            halved = halves(region, res)?;
            &halved
        }
        _ => region,
    };
    let loops: Vec<&[Segment]> = core::iter::once(region.outer().segments())
        .chain(region.holes().iter().map(scx_planar::Loop::segments))
        .collect();
    let (mut runs, placed, middle) = walk.stations(plane, &laws, zone, reach, &loops)?;
    if walk.closed && !walk.closes_on_corner() {
        close(&mut runs, &loops, zone)?;
    }
    let stations = runs.iter().map(Vec::len).sum::<usize>() - (runs.len() - 1);
    let body = if let ([run], false) = (runs.as_slice(), walk.closed) {
        lofted(region, run, cx, budget)?
    } else {
        stitched(region, &runs, &loops, walk.closed, cx, budget)?
    };
    Ok(Made {
        body,
        faces: PathSwept {
            basis: Some(Basis::Sampled {
                owed: Owed::PathSkin,
            }),
            stations,
            placed,
            middle,
        },
    })
}

/// The region and its plane moved so that the plane's origin is the path's `start`, when
/// `start` lies on the plane (within `zone`) but more than `zone` from its origin: the region
/// translated in its plane by as much the other way, every point of the profile where it
/// was (the pin's `profile_at_path_start`, the only placement the app asks for, #1450: a
/// sketch profile lying round the path keeps its place). `None` where nothing moves; a start
/// off the plane is left to the placement check (`Refusal::Placement`).
///
/// # Errors
///
/// [`PathSweepCause::Cap`] where the translated loops are not a region at its resolution.
fn re_origin(
    region: &Region,
    plane: &Frame,
    start: Point3,
    zone: f64,
) -> Result<Option<(Region, Frame)>, PathSweepCause> {
    let d = start - plane.origin();
    let (a, b) = (d.dot(plane.x().as_vec()), d.dot(plane.y().as_vec()));
    if d.dot(plane.z().as_vec()).abs() > zone || fmath::hypot(a, b) <= zone {
        return Ok(None);
    }
    let by = Vec2::new(-a, -b);
    let moved = |l: &[Segment]| l.iter().map(|s| s.translated(by)).collect::<Vec<_>>();
    let holes = region.holes().iter().map(|h| moved(h.segments())).collect();
    let region = Region::new(moved(region.outer().segments()), holes, region.resolution())
        .map_err(PathSweepCause::Cap)?;
    let origin = plane.origin() + plane.x().as_vec() * a + plane.y().as_vec() * b;
    let plane = Frame::new(origin, plane.z().as_vec(), plane.x().as_vec())
        .ok_or(PathSweepCause::Station)?;
    Ok(Some((region, plane)))
}

/// An open path with no corner: each loop's tube the loft through the sections, the holes'
/// subtracted from the outer one's.
fn lofted(
    region: &Region,
    run: &[Placed],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, PathSweepCause> {
    let mut tube = |segments: &[Segment], cx: &mut Cx<'_>| -> Result<Brep, PathSweepCause> {
        let sections = run
            .iter()
            .map(|p| {
                let (f, map) = p.local()?;
                Ok(Section::new(f, mapped(segments, &map)?))
            })
            .collect::<Result<Vec<_>, PathSweepCause>>()?;
        Ok(cx
            .metered(budget, |cx| loft(&sections, &Loft::new(), cx))?
            .body)
    };
    let mut body = tube(region.outer().segments(), cx)?;
    for hole in region.holes() {
        let tool = tube(hole.segments(), cx)?;
        body = boolean(&body, &tool, BooleanOp::Subtract, cx)
            .map_err(PathSweepCause::Boolean)?
            .body;
    }
    Ok(body)
}

/// A closed path, or one with corners (module docs): each loop's sheet lofted along each run,
/// the runs meeting on their shared mitre sections, an open path's ends capped, all stitched
/// into one solid (a hole's tube round a closed path is a cavity of it).
fn stitched(
    region: &Region,
    runs: &[Vec<Placed>],
    loops: &[&[Segment]],
    closed: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, PathSweepCause> {
    let mut sheets = Vec::with_capacity(loops.len() * runs.len() + 2);
    for segments in loops {
        for run in runs {
            let sections = run
                .iter()
                .map(|p| sides(p, segments))
                .collect::<Result<Vec<_>, _>>()?;
            let sheet = cx.metered(budget, |cx| {
                loft_sheet(&sections, ROUND_DEGREE, [Leave::default(); 2], cx)
            })?;
            sheets.push(sheet.body);
        }
    }
    if !closed {
        let ends = [
            runs.first().and_then(|r| r.first()),
            runs.last().and_then(|r| r.last()),
        ];
        for end in ends {
            let end = end.ok_or(PathSweepCause::Station)?;
            sheets.push(cap(region, end, cx)?);
        }
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    let stitched = cx
        .metered(budget, |cx| stitch(&refs, Want::Solid, cx))
        .map_err(PathSweepCause::Stitch)?;
    Ok(stitched.done.body)
}

/// The planar face closing an open cornered path's end: the region carried onto its (square)
/// section ([`Placed::local`]).
fn cap(region: &Region, end: &Placed, cx: &mut Cx<'_>) -> Result<Brep, PathSweepCause> {
    let (f, map) = end.local()?;
    let holes = region
        .holes()
        .iter()
        .map(|h| mapped(h.segments(), &map))
        .collect::<Result<Vec<_>, _>>()?;
    let placed = Region::new(
        mapped(region.outer().segments(), &map)?,
        holes,
        cx.doc.resolution(),
    )
    .map_err(PathSweepCause::Cap)?;
    Ok(sheet(&[placed], &f, cx)?.body)
}

/// `segments` carried by `map`, an affine map of their plane (`z` kept): an arc's image is
/// the circle's or ellipse's `Circle::transformed` gives; a whole circle's must be a circle
/// (one stretched is cut in halves first, `halves`).
fn mapped(segments: &[Segment], map: &Affine) -> Result<Vec<Segment>, PathSweepCause> {
    let make = |e: CurveError| PathSweepCause::Make(e.into());
    let flat = |q: Point2| Point3::new(q.x, q.y, 0.0);
    let p = |q: Point2| {
        let r = map.apply(flat(q));
        Point2::new(r.x, r.y)
    };
    // the image of the circle about `centre` through `from`, run in `sense`
    let image = |centre: Point2, from: Point2, sense: Sense| -> Result<Curve, PathSweepCause> {
        let frame = Frame::new(
            flat(centre),
            Vec3::new(0.0, 0.0, 1.0),
            flat(from) - flat(centre),
        )
        .ok_or(PathSweepCause::Station)?;
        let radius = Length::from_mm(centre.distance(from));
        let circle = Circle::new(frame, radius, sense).map_err(make)?;
        Ok(circle.transformed(map).map_err(make)?.0)
    };
    let arc = |curve: &Curve, start: Point2, end: Point2| -> Result<Segment, PathSweepCause> {
        let centre = |f: &Frame| Point2::new(f.origin().x, f.origin().y);
        match curve {
            Curve::Circle(c) => Ok(Segment::Arc {
                centre: centre(c.frame()),
                start,
                end,
                sense: c.sense(),
            }),
            Curve::Ellipse(e) => {
                let x = e.frame().x().as_vec() * e.semi_x().mm();
                Ok(Segment::Ellipse {
                    centre: centre(e.frame()),
                    major: Vec2::new(x.x, x.y),
                    ratio: e.semi_y().mm() / e.semi_x().mm(),
                    start,
                    end,
                    sense: e.sense(),
                })
            }
            _ => Err(PathSweepCause::Segment),
        }
    };
    let mut out = Vec::with_capacity(segments.len());
    for s in segments {
        match *s {
            Segment::Line { start, end } => out.push(Segment::Line {
                start: p(start),
                end: p(end),
            }),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => out.push(arc(&image(centre, start, sense)?, p(start), p(end))?),
            Segment::Circle {
                centre,
                radius,
                sense,
            } => {
                let seam = Point2::new(centre.x + radius, centre.y);
                let Curve::Circle(c) = image(centre, seam, sense)? else {
                    return Err(PathSweepCause::Segment);
                };
                out.push(Segment::Circle {
                    centre: p(centre),
                    radius: c.radius().mm(),
                    sense,
                });
            }
            _ => return Err(PathSweepCause::Segment),
        }
    }
    Ok(out)
}

/// `region` with each whole circle as its two halves from its seam.
fn halves(region: &Region, res: Resolution) -> Result<Region, PathSweepCause> {
    let split = |segments: &[Segment]| -> Vec<Segment> {
        segments
            .iter()
            .flat_map(|s| match *s {
                Segment::Circle {
                    centre,
                    radius,
                    sense,
                } => {
                    let seam = Point2::new(centre.x + radius, centre.y);
                    let far = Point2::new(centre.x - radius, centre.y);
                    vec![
                        Segment::arc(centre, seam, far, sense),
                        Segment::arc(centre, far, seam, sense),
                    ]
                }
                other => vec![other],
            })
            .collect()
    };
    Region::new(
        split(region.outer().segments()),
        region.holes().iter().map(|h| split(h.segments())).collect(),
        res,
    )
    .map_err(PathSweepCause::Cap)
}

/// What places the profile at a free-form path's stations: the shape laws, or guide rails
/// read from the path's start.
enum Laws<'a> {
    Shaped(&'a Shape),
    Railed(RailGuide<'a>),
}

/// A free-form path's segments with their lengths, its corners, and whether it ends where it
/// starts.
struct Walk<'a> {
    segs: &'a [PathSeg],
    lengths: Vec<f64>,
    total: f64,
    /// The joins (segment `j` to `j + 1`) that are corners, in order; a closed path's
    /// closing join (the last segment to the first) last, as `segs.len() - 1`.
    corners: Vec<usize>,
    closed: bool,
}

impl<'a> Walk<'a> {
    /// The walk of `segs`, its joints read for a section reaching at most `reach`
    /// (`scx_make::is_smooth_joint`, the exact sweep's rule).
    fn new(segs: &'a [PathSeg], res: Resolution, reach: f64) -> Result<Self, PathSweepCause> {
        let zone = res.zone().mm();
        let lengths: Vec<f64> = segs
            .iter()
            .map(|s| s.length().ok_or(PathCause::Interval))
            .collect::<Result<_, _>>()?;
        let total: f64 = lengths.iter().sum();
        if !(total > 0.0 && total.is_finite()) {
            return Err(PathCause::Interval.into());
        }
        let unit = |t: Vec3| t.normalized().ok_or(PathCause::Interval);
        let mut corners = Vec::new();
        for (join, w) in segs.windows(2).enumerate() {
            let [a, b] = w else { continue };
            let (Some((_, ta)), Some((tb, _))) = (a.tangents(), b.tangents()) else {
                return Err(PathCause::Interval.into());
            };
            if !is_smooth_joint(unit(ta)?, unit(tb)?, reach, res) {
                corners.push(join);
            }
        }
        let (Some(first), Some(last)) = (segs.first(), segs.last()) else {
            return Err(PathCause::Interval.into());
        };
        let closed = first.start().distance(last.end()) <= zone;
        if closed {
            let (Some((t0, _)), Some((_, t1))) = (first.tangents(), last.tangents()) else {
                return Err(PathCause::Interval.into());
            };
            if !is_smooth_joint(unit(t1)?, unit(t0)?, reach, res) {
                corners.push(segs.len() - 1);
            }
        }
        Ok(Self {
            segs,
            lengths,
            total,
            corners,
            closed,
        })
    }

    /// Whether a closed path closes on a corner.
    fn closes_on_corner(&self) -> bool {
        self.closed && self.corners.last() == Some(&(self.segs.len() - 1))
    }

    /// The point and unit tangent a fraction `f` of the way along by arc length.
    fn at(&self, f: f64) -> Result<(Point3, Vec3), PathSweepCause> {
        let mut left = f.clamp(0.0, 1.0) * self.total;
        let last = self.segs.len().saturating_sub(1);
        for (i, (seg, &l)) in self.segs.iter().zip(&self.lengths).enumerate() {
            if left <= l || i == last {
                let x = if l > 0.0 { (left / l).min(1.0) } else { 0.0 };
                return seg.along(x).ok_or_else(|| PathCause::Interval.into());
            }
            left -= l;
        }
        Err(PathCause::Interval.into())
    }

    /// The joints' fractions, after the start: joint `j` ends segment `j`.
    fn joints(&self) -> Vec<f64> {
        self.lengths
            .iter()
            .scan(0.0, |run, l| {
                *run += l;
                Some(*run / self.total)
            })
            .take(self.lengths.len().saturating_sub(1))
            .collect()
    }

    /// The tangent's turn (radians): arcs in closed form, spans by sampled tangents.
    fn turn(&self) -> f64 {
        self.segs
            .iter()
            .map(|s| match *s {
                PathSeg::Line { .. } => 0.0,
                PathSeg::Arc { angle, .. } => angle.abs(),
                PathSeg::Bezier(b) => {
                    let ts: Vec<Vec3> = (0..=TURN_SAMPLES)
                        .filter_map(|i| b.derivative(i as f64 / TURN_SAMPLES as f64))
                        .filter_map(|d| d.normalized().map(UnitVec3::as_vec))
                        .collect();
                    ts.windows(2)
                        .map(|w| match w {
                            [a, c] => fmath::atan2(a.cross(*c).length(), a.dot(*c)),
                            _ => 0.0,
                        })
                        .sum()
                }
            })
            .sum()
    }

    /// The sections at the stations, in runs between the corners (module docs): each run's
    /// last section the mitre its next run starts on, the square stations near a mitre slid
    /// towards it ([`Walk::ramp`]). `reach` is the profile's, unscaled.
    fn stations(
        &self,
        plane: &Frame,
        laws: &Laws<'_>,
        zone: f64,
        reach: f64,
        loops: &[&[Segment]],
    ) -> Result<Stations, PathSweepCause> {
        let (p0, t0v) = self.at(0.0)?;
        let t0 = t0v.normalized().ok_or(PathCause::Interval)?;
        let offset = plane.origin().distance(p0);
        let tilt = (plane.z().as_vec() - t0v).length();
        let square = !matches!(
            laws,
            Laws::Shaped(Shape {
                orientation: scx_make::Orientation::Parallel { .. },
                ..
            })
        );
        if !(offset <= zone && (!square || tilt <= G1_TANGENTS)) {
            return Err(MakeError::Refused(Refusal::Placement { offset, tilt }).into());
        }
        let (twist, rail_points) = match laws {
            Laws::Shaped(shape) => (shape.twist.abs(), 0),
            Laws::Railed(guide) => (0.0, guide.control_points()),
        };
        let by_turn = ((twist + self.turn()).to_degrees()).ceil();
        let n = if by_turn.is_finite() && by_turn >= 0.0 {
            by_turn as usize
        } else {
            MAX_SKIN_STATIONS
        }
        .max(rail_points.saturating_sub(1))
        .clamp(MIN_SKIN_STATIONS, MAX_SKIN_STATIONS);
        let joints = self.joints();
        let mut at: Vec<f64> = (0..=n).map(|j| j as f64 / n as f64).collect();
        at.extend(joints.iter().copied());
        at.sort_by(f64::total_cmp);
        at.dedup();

        // The frame chain: the reference axis r carried by double reflection, turned at a
        // corner by the corner's rotation (the arriving and the leaving station both kept),
        // and round a closed path its closing turn spread over the path (module docs).
        let mut r = plane.x().as_vec();
        let (mut x, mut t) = (p0, t0v);
        let mut prev = 0.0;
        let mut chain = Vec::with_capacity(at.len() + self.corners.len());
        let mut mitres = Vec::with_capacity(self.corners.len());
        let unit = |v: Vec3| v.normalized().ok_or(PathSweepCause::Station);
        for &u in &at {
            let corner = self
                .corners
                .iter()
                .find(|&&j| joints.get(j) == Some(&u))
                .copied();
            // a corner's tangents are its segments' own: the arc-length walk may round onto
            // the leaving segment there
            let tangent = |i: usize, end: bool| {
                self.segs
                    .get(i)
                    .and_then(PathSeg::tangents)
                    .map(|(a, b)| if end { b } else { a })
                    .ok_or(PathCause::Interval)
            };
            let turn = corner
                .map(|join| -> Result<_, PathCause> {
                    let at = self.segs.get(join).ok_or(PathCause::Interval)?.end();
                    Ok((join, (at, tangent(join, true)?), tangent(join + 1, false)?))
                })
                .transpose()?;
            for j in 1..=SUBSTEPS {
                let f = prev + (u - prev) * (j as f64 / SUBSTEPS as f64);
                let (x1, t1) = match turn {
                    Some((_, end, _)) if j == SUBSTEPS => end,
                    _ => self.at(f)?,
                };
                (r, x, t) = (reflect(r, x, t, x1, t1).unwrap_or(r), x1, t1);
            }
            prev = u;
            chain.push(CurveStation {
                param: u,
                at: x,
                tangent: unit(t)?,
                normal: unit(r)?,
            });
            if let Some((join, _, leaving)) = turn {
                let (corner, whole, half) =
                    corner_turn(unit(t)?, unit(leaving)?, x, join + 1).map_err(MakeError::from)?;
                mitres.push((chain.len() - 1, corner, half));
                (r, t) = (whole.apply(r), leaving);
                chain.push(CurveStation {
                    param: u,
                    at: x,
                    tangent: unit(t)?,
                    normal: unit(r)?,
                });
            }
        }
        if self.closes_on_corner() {
            // the closing corner: the start's tangent leaves the end, and the frame turned
            // onto it closes (spread like a smooth closed path's)
            let last = chain.last().ok_or(PathSweepCause::Station)?;
            let leaving = self
                .segs
                .first()
                .and_then(PathSeg::tangents)
                .ok_or(PathCause::Interval)?
                .0;
            let (corner, whole, half) =
                corner_turn(last.tangent, unit(leaving)?, last.at, 0).map_err(MakeError::from)?;
            let station = CurveStation {
                param: last.param,
                at: last.at,
                tangent: unit(leaving)?,
                normal: unit(whole.apply(last.normal.as_vec()))?,
            };
            mitres.push((chain.len() - 1, corner, half));
            chain.push(station);
        }
        if self.closed {
            spread_closing(&mut chain);
        }
        let place = |c: &CurveStation, tangent: UnitVec3, normal: Vec3| {
            Ok::<_, PathSweepCause>(Station {
                at: c.at,
                tangent,
                turn: frame_rotation((t0, plane.x().as_vec()), (tangent, normal))
                    .ok_or(PathSweepCause::Station)?,
            })
        };
        let law = |c: &CurveStation| -> Result<Placement, PathSweepCause> {
            Ok(match laws {
                Laws::Shaped(shape) => {
                    let station = place(c, c.tangent, c.normal.as_vec())?;
                    placement_at(&station, plane.z(), shape, (p0, t0), c.param)?
                }
                Laws::Railed(guide) => guide.place((c.at, c.tangent), Stop::At(c.param))?,
            })
        };
        let square = |c: &CurveStation| -> Result<Placed, PathSweepCause> {
            Ok(Placed::of(&law(c)?, plane, c.param, c.tangent.as_vec()))
        };
        // the profile's placements at the start, the station nearest half way and the end
        // (three more of the laws' closed forms, not one a station)
        let half = chain
            .iter()
            .min_by(|a, b| (a.param - 0.5).abs().total_cmp(&(b.param - 0.5).abs()));
        let (Some(first), Some(half), Some(end)) = (chain.first(), half, chain.last()) else {
            return Err(PathSweepCause::Station);
        };
        let placed = [law(first)?, law(half)?, law(end)?];
        let middle = half.param;
        let mut runs = vec![Vec::new()];
        let mut slides: Vec<[Option<Slide>; 2]> = vec![[None, None]];
        let mut skip = false;
        for (i, c) in chain.iter().enumerate() {
            if core::mem::take(&mut skip) {
                continue;
            }
            let Some((_, corner, half)) = mitres.iter().find(|(m, _, _)| *m == i) else {
                runs.last_mut()
                    .ok_or(PathSweepCause::Station)?
                    .push(square(c)?);
                continue;
            };
            // the leaving station is the mitre's too
            skip = true;
            let Laws::Shaped(shape) = laws else {
                return Err(MakeError::Unsupported(Unsupported::RailsAtCorner).into());
            };
            let leaving = chain.get(i + 1).ok_or(PathSweepCause::Station)?;
            let bisector = unit(half.apply(c.tangent.as_vec()))?;
            let station = place(c, bisector, half.apply(c.normal.as_vec()))?;
            let placed =
                placement_at_corner(&station, corner, plane.z(), shape, (p0, t0), c.param)?;
            let mitre = Placed::of(&placed, plane, c.param, bisector.as_vec());
            let arriving = Slide::onto(&square(c)?, &mitre, reach);
            let left = Slide::onto(&square(leaving)?, &mitre, reach);
            runs.last_mut().ok_or(PathSweepCause::Station)?.push(mitre);
            if let Some(ends) = slides.last_mut() {
                ends[1] = Some(arriving);
            }
            runs.push(vec![mitre]);
            slides.push([Some(left), None]);
        }
        if self.closes_on_corner() {
            // the run the closing mitre started is the first one's start: the profile placed
            // by the laws at the start must come back onto itself at the end
            let wrap = runs.pop();
            let (Some(&[mitre]), Some([left, _]), Some(start), Some(end)) =
                (wrap.as_deref(), slides.pop(), chain.first(), chain.last())
            else {
                return Err(PathSweepCause::Station);
            };
            let off = gap(&square(start)?, &square(end)?, loops)?;
            if off > zone {
                return Err(MakeError::Refused(Refusal::ClosedTurned { off }).into());
            }
            if let (Some(first), Some(ends)) = (
                runs.first_mut().and_then(|r| r.first_mut()),
                slides.first_mut(),
            ) {
                *first = Placed { u: 0.0, ..mitre };
                ends[0] = left;
            }
        }
        for (run, ends) in runs.iter_mut().zip(slides) {
            self.ramp(run, ends)?;
        }
        Ok((runs, placed, middle))
    }

    /// Slides the square stations of `run` near its mitres onto them (module docs): a station
    /// `d` from a mitre whose slide reaches at most `most`, within `z = RAMP most` of it, is
    /// slid `1 - d / z` of the way. Refused (`Refusal::MitresMeet`, the run's first segment
    /// as the piece) where the slides of its two ends reach across the run, whose walls
    /// would fold; the ramps are shortened to fit a shorter run.
    fn ramp(&self, run: &mut [Placed], [a, b]: [Option<Slide>; 2]) -> Result<(), PathSweepCause> {
        let (Some(first), Some(last)) = (run.first().copied(), run.last().copied()) else {
            return Err(PathSweepCause::Station);
        };
        let length = (last.u - first.u) * self.total;
        let most = |s: Option<Slide>| s.map_or(0.0, |s| s.most);
        let need = most(a) + most(b);
        if need >= length {
            let piece = self.joints().iter().take_while(|&&j| j <= first.u).count();
            return Err(MakeError::Refused(Refusal::MitresMeet { piece }).into());
        }
        let ramp = if need > 0.0 {
            RAMP.min(length / need)
        } else {
            RAMP
        };
        let n = run.len();
        for p in run.iter_mut().take(n.saturating_sub(1)).skip(1) {
            let from_ends = [(p.u - first.u) * self.total, (last.u - p.u) * self.total];
            for (slide, d) in [a, b].into_iter().zip(from_ends) {
                let Some(slide) = slide else { continue };
                let z = ramp * slide.most;
                if d < z {
                    *p = p.slid(&slide, 1.0 - d / z);
                }
            }
        }
        Ok(())
    }
}

/// The sections in runs between the corners, and the profile's placements at the start, the
/// station nearest half way (its fraction) and the end ([`PathSwept::placed`]).
type Stations = (Vec<Vec<Placed>>, [Placement; 3], f64);

/// How far a mitre moves the profile along the path from the square section at its corner:
/// the profile's point `q` by `off + sx q.x + sy q.y` (affine in `q`), at most `most`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Slide {
    off: f64,
    sx: f64,
    sy: f64,
    most: f64,
}

impl Slide {
    /// The slide from the `square` section onto the `mitre`, along the square one's tangent,
    /// for a profile reaching `reach` from its origin.
    fn onto(square: &Placed, mitre: &Placed, reach: f64) -> Self {
        let t = square.along;
        let (off, sx, sy) = (
            (mitre.origin - square.origin).dot(t),
            (mitre.x - square.x).dot(t),
            (mitre.y - square.y).dot(t),
        );
        Self {
            off,
            sx,
            sy,
            most: off.abs() + reach * fmath::hypot(sx, sy),
        }
    }
}

/// A section placed at a station: the profile's point `q` goes to `origin + x q.x + y q.y`
/// (`x`, `y` square and of one length `k` but at a mitre, which stretches them).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Placed {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    /// The fraction of the path's arc length.
    u: f64,
    /// The path's unit tangent there (at a mitre, the bisector).
    along: Vec3,
}

impl Placed {
    fn of(placement: &Placement, plane: &Frame, u: f64, along: Vec3) -> Self {
        Self {
            origin: placement.place(plane.origin()),
            x: placement.apply(plane.x().as_vec()),
            y: placement.apply(plane.y().as_vec()),
            u,
            along,
        }
    }

    /// The section slid `by` of `slide` along its tangent: still an affine image of the
    /// profile, and on a straight run still on the walls.
    fn slid(self, slide: &Slide, by: f64) -> Self {
        let t = self.along;
        Self {
            origin: self.origin + t * (slide.off * by),
            x: self.x + t * (slide.sx * by),
            y: self.y + t * (slide.sy * by),
            ..self
        }
    }

    /// Where the profile's point `q` goes.
    fn at(&self, q: Point2) -> Point3 {
        self.origin + self.x * q.x + self.y * q.y
    }

    /// A frame on the section, its x the image of the profile's, and the map of the profile's
    /// plane into that frame's own (`z` kept): a scaling for a square section.
    fn local(&self) -> Result<(Frame, Affine), PathSweepCause> {
        let f =
            Frame::new(self.origin, self.x.cross(self.y), self.x).ok_or(PathSweepCause::Station)?;
        let (fx, fy) = (f.x().as_vec(), f.y().as_vec());
        let map = Affine::from_axes(
            Vec3::new(self.x.length(), 0.0, 0.0),
            Vec3::new(self.y.dot(fx), self.y.dot(fy), 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
        );
        Ok((f, map))
    }

    /// The map of the profile's plane (`x`, `y` of the world) onto the section.
    fn map(&self) -> Result<Affine, PathSweepCause> {
        let z = self
            .x
            .cross(self.y)
            .normalized()
            .ok_or(PathSweepCause::Station)?;
        Ok(Affine::from_axes(self.x, self.y, z.as_vec(), self.origin))
    }
}

/// Brings a closed path's last section onto its first (module docs): the profile, placed on
/// the closed frame by the laws, must come back within `zone` of itself, or it is
/// `Refusal::ClosedTurned`. The last station is then the first.
fn close(runs: &mut [Vec<Placed>], loops: &[&[Segment]], zone: f64) -> Result<(), PathSweepCause> {
    let (Some(&first), Some(&last)) = (
        runs.first().and_then(|r| r.first()),
        runs.last().and_then(|r| r.last()),
    ) else {
        return Err(PathSweepCause::Station);
    };
    let off = gap(&first, &last, loops)?;
    if off > zone {
        return Err(MakeError::Refused(Refusal::ClosedTurned { off }).into());
    }
    if let Some(end) = runs.last_mut().and_then(|r| r.last_mut()) {
        *end = first;
    }
    Ok(())
}

/// The farthest a point that fixes a loop segment (its ends, its centre, a circle's start) lies
/// at section `b` from where it lies at section `a`.
fn gap(a: &Placed, b: &Placed, loops: &[&[Segment]]) -> Result<f64, PathSweepCause> {
    let mut off: f64 = 0.0;
    for segments in loops {
        for s in *segments {
            let points = match *s {
                Segment::Line { start, end } => vec![start, end],
                Segment::Arc {
                    centre, start, end, ..
                } => vec![centre, start, end],
                Segment::Circle { centre, radius, .. } => {
                    vec![centre, Point2::new(centre.x + radius, centre.y)]
                }
                _ => return Err(PathSweepCause::Segment),
            };
            for q in points {
                off = off.max(a.at(q).distance(b.at(q)));
            }
        }
    }
    Ok(off)
}

/// A loop placed at a section in space, as the curves of a lofted sheet's section, each
/// running the way the segment does: the profile's lines and circles in its plane carried by
/// the section's map, so a mitre's stretch makes a circle an ellipse (in rational form).
fn sides(p: &Placed, segments: &[Segment]) -> Result<Vec<PatchSide>, PathSweepCause> {
    let map = p.map()?;
    let make = |e: CurveError| PathSweepCause::Make(e.into());
    let flat = |q: Point2| Point3::new(q.x, q.y, 0.0);
    // A circle's rational form in the profile's plane, its control points carried by the
    // map (exact for an affine map, the weights kept): every section's form of a loop shares
    // its knots and weights, so the loft pairs the images of one profile point (a circle's
    // own image under a stretch is an ellipse whose angle starts elsewhere).
    let circle = |centre: Point2, from: Point2, radius: f64, sense: Sense, span: f64| {
        let frame = Frame::new(
            flat(centre),
            Vec3::new(0.0, 0.0, 1.0),
            flat(from) - flat(centre),
        )
        .ok_or(PathSweepCause::Station)?;
        let local = Circle::new(frame, Length::from_mm(radius), sense).map_err(make)?;
        let interval = Extent1d::new(0.0, span).ok_or(PathSweepCause::Station)?;
        let form = Curve::Circle(local).nurbs_over(interval).map_err(make)?;
        let points = form
            .points()
            .iter()
            .map(|&[x, y, z]| {
                let q = map.apply(Point3::new(x, y, z));
                [q.x, q.y, q.z]
            })
            .collect();
        let weights = form.weights().map(<[f64]>::to_vec);
        let placed = NurbsCurve::new(form.knot_vector().clone(), points, weights)
            .map_err(|e| make(CurveError::Nurbs(e)))?;
        Ok(PatchSide::new(
            Curve::Nurbs(Arc::new(placed)),
            form.domain(),
        ))
    };
    segments
        .iter()
        .map(|s| match *s {
            Segment::Line { start, end } => {
                let line = Line::new(flat(start), flat(end) - flat(start))
                    .and_then(|l| l.transformed(&map))
                    .map_err(make)?;
                let interval = Extent1d::new(0.0, 1.0).ok_or(PathSweepCause::Station)?;
                Ok(PatchSide::new(Curve::Line(line), interval))
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, w) = (start - centre, end - centre);
                let ccw = fmath::atan2(u.x * w.y - u.y * w.x, u.x * w.x + u.y * w.y);
                let along = if sense == Sense::Forward { ccw } else { -ccw };
                let span = if along <= 0.0 { along + TAU } else { along };
                circle(centre, start, u.length(), sense, span)
            }
            Segment::Circle {
                centre,
                radius,
                sense,
            } => circle(
                centre,
                Point2::new(centre.x + radius, centre.y),
                radius,
                sense,
                TAU,
            ),
            _ => Err(PathSweepCause::Segment),
        })
        .collect()
}
