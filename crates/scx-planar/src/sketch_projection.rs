// Written for solidcorex. Apache-2.0.
//! The plane-to-plane core of projecting a sketch's geometry onto another sketch plane
//! (research 86 IN3; the pin's `curve::conic_projection`, which moved there from the
//! application's document layer and is not upstream).
//!
//! | scx                       | pin                                     |
//! |---------------------------|-----------------------------------------|
//! | [`PlaneRelation`], [`plane_relation`] | `PlaneRelation`, `plane_relation` |
//! | [`project_points`]        | `project_points`                        |
//! | [`projection_scale`]      | `projection_scale`                      |
//! | [`project_ellipse`]       | `project_ellipse`                       |
//! | [`line_or_point`]         | `line_or_point`                         |
//! | [`coalesce_linear`]       | `coalesce_linear`                       |
//! | [`circle_plane`]          | `circle_plane`                          |
//! | [`classify_control`]      | `classify_control`                      |
//! | [`classify_control_at_plane`] | `classify_control_at_plane`         |
//! | [`project_control`]       | `project_control_between`; ops `project_control` |
//! | [`project_beziers`]       | ops `project_beziers`                   |
//! | [`project_fit`]           | ops `project_fit`                       |
//! | [`one_arc_chain`]         | `one_arc_chain`                         |
//! | [`project_arcs`]          | `project_arcs`; ops `project_arcs` (the chain check first) |
//! | [`classify_pieces`]       | `classify_pieces`; ops `classify_pieces` (joints merged first) |
//! | [`SketchImage`]           | `Projection`                            |
//! | [`SketchPiece`]           | `PlanarPiece`                           |
//! | [`split_spline_at`]       | `split_planar_at`; ops `split_spline_at` |
//!
//! The kernel and ops layers of the pin are one function each here (research 88 R10K2).
//! A control spline is a [`NurbsCurve`] (the pin's `PlanarSpline`), checked and bounded by
//! [`control_spline`](crate::control_spline). A projected arc piece that stays a conic is
//! [`SketchImage::Segment`] of a [`Seg2::Conic`] carrying the apex weight `w` (the pin's
//! `Conic` arm carries `rho = w / (1 + w)`).
//!
//! **Tolerances.** Unlike the rest of this crate these are the pin's fixed sketch
//! tolerances, kept as the pin's, each named: [`PARALLEL`] (`|a x b|` of the unit
//! normals), [`MIN_LENGTH`] (a line shorter than this is its point; an ellipse whose minor
//! radius is not above it is not an ellipse), [`COLLAPSE`] (a linear image with no
//! length), and the relative roundoff budgets `64 eps` and `128 eps`. They are the
//! application's sketch rules, not a modelling tolerance of the kernel.
//!
//! Differences from the pin, in scx idiom: frames are [`Frame`] (right-handed, so its `z`
//! is the pin's `x x y`; a pin frame that is not right-handed has no [`Frame`]); an image
//! is a [`SketchImage`]; an ellipse or control point past the sketch's limits is
//! [`SketchProjectionError::OutOfRange`]; a control spline refused is
//! [`SketchProjectionError::Control`].
//!
//! **Joints merged.** [`classify_pieces`] first takes out of a polynomial spline of degree 2
//! or more the copies of its interior knots it loses within `EFF_ZERO (1 + extent)` per copy
//! ([`NurbsCurve::remove_knot`], certified against the curve before each knot), its ends
//! kept bit for bit, as the pin's ops layer (`spline_projection::merge_planar_joints`): a
//! fillet rail stored a Hermite piece per station is one spline again.

use core::fmt;

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::EFF_ZERO;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::control_spline::{
    ControlError, check_control, fit_splines, linear_image, split_to_limit, uniform_spline,
};
use crate::profile::{MAX_BEZIER_DEGREE, Seg2};
use crate::spline::{Closure, MAX_SPLINE_POINTS};

/// Two unit normals whose cross product is shorter than this are parallel.
pub const PARALLEL: f64 = 1e-9;
/// A sketch's shortest line (and smallest minor radius), millimetres.
pub const MIN_LENGTH: f64 = 1e-7;
/// A linear image spanning no more than this is its first point.
pub const COLLAPSE: f64 = 1e-9;

/// The relation of two sketch planes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PlaneRelation {
    /// Their normals are parallel ([`PARALLEL`]).
    pub parallel: bool,
    /// The source plane is seen edge on: its normals' dot is within `64 eps` of zero.
    pub edge_on: bool,
    /// The projection reverses orientation (the normals point apart).
    pub flip: bool,
}

/// The image of sketch geometry in the target plane.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SketchImage {
    /// An exact native piece as it is, or a projected arc piece as a [`Seg2::Conic`].
    Segment(Seg2),
    /// An exact control spline.
    Spline {
        /// The spline.
        curve: NurbsCurve<2>,
        /// The degree the source asked for when it gave no knots (uniform knots; a short
        /// spline's `curve` has a lower degree), `None` for explicit knots.
        uniform: Option<usize>,
    },
    /// A point.
    Point(Point2),
    /// The whole extent of a linear image.
    Line(Point2, Point2),
    /// A full ellipse: its centre, a point at the end of its major axis, its minor radius.
    Ellipse {
        /// Its centre.
        centre: Point2,
        /// The end of its major semi-axis.
        major: Point2,
        /// Its minor radius.
        minor: f64,
    },
}

/// A piece of sketch geometry already in the target plane.
#[derive(Debug, Clone, PartialEq)]
pub enum SketchPiece {
    /// A native piece.
    Seg(Seg2),
    /// A control spline.
    Spline(NurbsCurve<2>),
}

/// A control spline to project or classify.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ControlSpline<'a> {
    /// Points with no knots: the clamped uniform spline of `degree`
    /// ([`uniform_spline`](crate::control_spline::uniform_spline)).
    Uniform {
        /// The control points.
        points: &'a [Point2],
        /// The degree asked for.
        degree: usize,
    },
    /// A spline with its own knots and weights.
    Curve(&'a NurbsCurve<2>),
}

impl ControlSpline<'_> {
    fn points(&self) -> Vec<Point2> {
        match self {
            Self::Uniform { points, .. } => points.to_vec(),
            Self::Curve(c) => c.points().iter().map(|p| Point2::new(p[0], p[1])).collect(),
        }
    }
}

/// Why a projection is refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SketchProjectionError {
    /// The image reaches past the sketch's coordinate limit (or the limit is not a
    /// positive finite number).
    OutOfRange,
    /// A control spline is refused.
    Control(ControlError),
}

impl SketchProjectionError {
    /// Always [`ErrorKind::Refused`](scx_num::error::ErrorKind::Refused).
    #[must_use]
    pub const fn kind(&self) -> scx_num::error::ErrorKind {
        scx_num::error::ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::OutOfRange => "sketch_projection_out_of_range",
            Self::Control(e) => e.name(),
        }
    }
}

impl fmt::Display for SketchProjectionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutOfRange => f.write_str("the projected geometry exceeds the sketch's limits"),
            Self::Control(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for SketchProjectionError {}

impl From<ControlError> for SketchProjectionError {
    fn from(e: ControlError) -> Self {
        Self::Control(e)
    }
}

impl From<scx_nurbs::NurbsError> for SketchProjectionError {
    fn from(e: scx_nurbs::NurbsError) -> Self {
        Self::Control(ControlError::Nurbs(e))
    }
}

fn on_plane(f: &Frame, p: Point2) -> Point3 {
    f.origin() + Vec3::from(f.x()) * p.x + Vec3::from(f.y()) * p.y
}

fn in_plane(f: &Frame, w: Point3) -> Point2 {
    let d = w - f.origin();
    Point2::new(d.dot(f.x().into()), d.dot(f.y().into()))
}

/// The relation of the `source` and `target` sketch planes.
#[must_use]
pub fn plane_relation(source: &Frame, target: &Frame) -> PlaneRelation {
    let (a, b) = (Vec3::from(source.z()), Vec3::from(target.z()));
    let dot = a.dot(b);
    PlaneRelation {
        parallel: a.cross(b).length() < PARALLEL,
        edge_on: dot.abs() <= f64::EPSILON * 64.0,
        flip: dot < 0.0,
    }
}

/// `points` of the `source` plane projected square onto the `target` plane.
#[must_use]
pub fn project_points(source: &Frame, target: &Frame, points: &[Point2]) -> Vec<Point2> {
    points
        .iter()
        .map(|&p| in_plane(target, on_plane(source, p)))
        .collect()
}

/// The arithmetic scale of a projection: the larger of the planes' origins' distances
/// summed and the farthest of `points` from its plane's origin.
#[must_use]
pub fn projection_scale(source: &Frame, target: &Frame, points: &[Point2]) -> f64 {
    let o = |f: &Frame| (f.origin() - Point3::ORIGIN).length();
    points.iter().fold(o(source) + o(target), |s, p| {
        s.max(Vec2::new(p.x, p.y).length())
    })
}

/// The image of the ellipse about `source`'s origin with semi-axes `radii` along its x and
/// y: `Ok(None)` when the image is no ellipse (rank deficient, or its minor radius within
/// roundoff or [`MIN_LENGTH`]), left to the control-curve classifier as the pin's.
///
/// # Errors
///
/// [`SketchProjectionError::OutOfRange`] when the image's bounding box reaches `max_coord`.
pub fn project_ellipse(
    source: &Frame,
    radii: [f64; 2],
    target: &Frame,
    max_coord: f64,
) -> Result<Option<SketchImage>, SketchProjectionError> {
    let x = Vec3::from(source.x()) * radii[0];
    let y = Vec3::from(source.y()) * radii[1];
    let (tx, ty) = (Vec3::from(target.x()), Vec3::from(target.y()));
    let u = Vec2::new(x.dot(tx), x.dot(ty));
    let v = Vec2::new(y.dot(tx), y.dot(ty));
    let scale = u.length().max(v.length());
    if !(scale > 0.0 && scale.is_finite()) {
        return Ok(None);
    }
    let (u, v) = (u * (1.0 / scale), v * (1.0 / scale));
    // The image's Gram matrix [xx xy; xy yy]: its larger eigenvalue's root is the major
    // semi-axis; the determinant's root over it the minor.
    let xx = u.x * u.x + v.x * v.x;
    let yy = u.y * u.y + v.y * v.y;
    let xy = u.x * u.y + v.x * v.y;
    let large = ((xx + yy + fmath::hypot(xx - yy, 2.0 * xy)) * 0.5).sqrt();
    let small = (u.x * v.y - u.y * v.x).abs() / large;
    let major_radius = scale * large;
    let minor = scale * small;
    if !(minor > major_radius * f64::EPSILON * 128.0 && minor > MIN_LENGTH) {
        return Ok(None);
    }
    let angle = fmath::atan2(2.0 * xy, xx - yy) * 0.5;
    let centre = in_plane(target, source.origin());
    let o = |f: &Frame| (f.origin() - Point3::ORIGIN).length();
    let roundoff = (o(source) + o(target) + major_radius) * f64::EPSILON * 128.0;
    if minor <= roundoff {
        return Ok(None);
    }
    let major = centre + Vec2::new(fmath::cos(angle), fmath::sin(angle)) * major_radius;
    if !(max_coord.is_finite()
        && max_coord > 0.0
        && centre.x.abs() + scale * fmath::hypot(u.x, v.x) < max_coord
        && centre.y.abs() + scale * fmath::hypot(u.y, v.y) < max_coord
        && major.x.is_finite()
        && major.y.is_finite())
    {
        return Err(SketchProjectionError::OutOfRange);
    }
    Ok(Some(SketchImage::Ellipse {
        centre,
        major,
        minor,
    }))
}

/// The line from `a` to `b`, or `a` alone when they are within [`MIN_LENGTH`].
#[must_use]
pub fn line_or_point(a: Point2, b: Point2) -> SketchImage {
    if (b - a).length() <= MIN_LENGTH {
        SketchImage::Point(a)
    } else {
        SketchImage::Line(a, b)
    }
}

/// One source's linear images (points and lines, retracing or split) as its one complete
/// extent: the line through them from end to end, or its first point when it spans no more
/// than [`MIN_LENGTH`] (or [`COLLAPSE`] to its farthest point). Unchanged when there are
/// fewer than two, any is not linear, or they are not on one line within `128 eps` of their
/// scale.
#[must_use]
pub fn coalesce_linear(images: Vec<SketchImage>) -> Vec<SketchImage> {
    if images.len() < 2
        || images
            .iter()
            .any(|g| !matches!(g, SketchImage::Point(_) | SketchImage::Line(..)))
    {
        return images;
    }
    let points: Vec<Point2> = images
        .iter()
        .flat_map(|g| match *g {
            SketchImage::Point(p) => vec![p],
            SketchImage::Line(a, b) => vec![a, b],
            _ => Vec::new(),
        })
        .collect();
    let Some(&a) = points.first() else {
        return images;
    };
    let far = points
        .iter()
        .copied()
        .max_by(|p, q| (*p - a).length().total_cmp(&(*q - a).length()))
        .unwrap_or(a);
    let delta = far - a;
    let len = delta.length();
    if !len.is_finite() || len <= COLLAPSE {
        return vec![SketchImage::Point(a)];
    }
    let axis = Vec2::new(delta.x / len, delta.y / len);
    let tol = points
        .iter()
        .fold(1.0_f64, |s, p| s.max(Vec2::new(p.x, p.y).length()))
        * f64::EPSILON
        * 128.0;
    if points.iter().any(|&p| {
        let d = p - a;
        (axis.x * d.y - axis.y * d.x).abs() > tol
    }) {
        return images;
    }
    let [lo, hi] = points
        .iter()
        .map(|&p| (p - a).dot(axis))
        .fold([0.0_f64; 2], |[lo, hi], x| [lo.min(x), hi.max(x)]);
    if hi - lo <= MIN_LENGTH {
        vec![SketchImage::Point(a)]
    } else {
        vec![SketchImage::Line(a + axis * lo, a + axis * hi)]
    }
}

/// A candidate plane of a circular edge through its `samples` (at least four): the circle
/// through the first, a middle and the last sample (for a closed run, the first and the
/// thirds), with every sample within `1e-7` of its radius (at least 1) of it, as a frame
/// at its centre with x towards the first sample. A proposal only: the caller certifies the
/// circle in the frame before projecting its arcs, as the pin's.
#[must_use]
pub fn circle_plane(samples: &[Point3]) -> Option<Frame> {
    let n = samples.len();
    if n < 4 {
        return None;
    }
    let first = *samples.first()?;
    let last = *samples.last()?;
    let o = |p: Point3| (p - Point3::ORIGIN).length();
    let closed = first.distance(last) <= 1e-9 * o(first).max(1.0);
    let (a, b, c) = if closed {
        (
            first,
            *samples.get(n / 3)?,
            *samples.get(n.checked_mul(2)? / 3)?,
        )
    } else {
        (first, *samples.get(n / 2)?, last)
    };
    let (ab, ac) = (b - a, c - a);
    let nrm = ab.cross(ac);
    let l2 = nrm.length_squared();
    if l2 < 1e-24 {
        return None;
    }
    let centre = a
        + (nrm.cross(ab) * ac.length_squared() + ac.cross(nrm) * ab.length_squared())
            * (1.0 / (2.0 * l2));
    let radius = centre.distance(a);
    let len = nrm.length();
    if !(len > 1e-9 && len.is_finite()) {
        return None;
    }
    let normal = nrm * (1.0 / len);
    let tol = 1e-7 * radius.max(1.0);
    if !samples
        .iter()
        .all(|&p| (p.distance(centre) - radius).abs() < tol && (p - centre).dot(normal).abs() < tol)
    {
        return None;
    }
    let delta = first - centre;
    let dl = delta.length();
    if !(dl > 1e-9 && dl.is_finite()) {
        return None;
    }
    Frame::new(centre, normal, delta)
}

fn origin_length(f: &Frame) -> f64 {
    (f.origin() - Point3::ORIGIN).length()
}

/// The control spline `spline` with its points replaced by `points` (already in the target
/// plane), kept as a spline or certified to its point or line: the pin's `classify_control`.
fn classify(
    points: &[Point2],
    spline: &ControlSpline<'_>,
    world_scale: f64,
    collapse: bool,
    max_coord: f64,
) -> Result<SketchImage, SketchProjectionError> {
    let representable = |p: Point2| {
        p.x.is_finite() && p.y.is_finite() && p.x.abs() < max_coord && p.y.abs() < max_coord
    };
    if !points.iter().all(|&p| representable(p)) {
        return Err(SketchProjectionError::OutOfRange);
    }
    let (curve, uniform) = match *spline {
        ControlSpline::Uniform { degree, .. } => (uniform_spline(points, degree)?, Some(degree)),
        ControlSpline::Curve(c) => {
            let raw = points.iter().map(|p| [p.x, p.y]).collect();
            let weights = c.weights().map(<[f64]>::to_vec);
            (
                NurbsCurve::new(c.knot_vector().clone(), raw, weights)?,
                None,
            )
        }
    };
    if collapse {
        // `linear_image` checks the spline itself.
        let scale = points.iter().fold(world_scale.max(1.0), |s, p| {
            let square = p.x * p.x + p.y * p.y;
            s.max(if square.is_finite() {
                square.sqrt()
            } else {
                Vec2::new(p.x, p.y).length()
            })
        });
        if let Some([a, b]) = linear_image(&curve, scale * f64::EPSILON * 64.0)? {
            if !(representable(a) && representable(b)) {
                return Err(SketchProjectionError::OutOfRange);
            }
            return Ok(line_or_point(a, b));
        }
    } else {
        check_control(&curve, MAX_SPLINE_POINTS)?;
    }
    Ok(SketchImage::Spline { curve, uniform })
}

/// `spline`, already in the target plane, kept exactly ([`SketchImage::Spline`]) or, with
/// `collapse`, its point or the complete extent of its line when its controls lie on one
/// line within `64 eps` of the larger of `world_scale`, 1 and its farthest point from the
/// origin ([`linear_image`]): a rank collapse to roundoff, never a modelling tolerance.
///
/// # Errors
///
/// [`SketchProjectionError::OutOfRange`] when a control point or the line's extent reaches
/// `max_coord` (checked before anything is built); [`SketchProjectionError::Control`] for a
/// spline [`check_control`] refuses.
pub fn classify_control(
    spline: ControlSpline<'_>,
    world_scale: f64,
    collapse: bool,
    max_coord: f64,
) -> Result<SketchImage, SketchProjectionError> {
    classify(&spline.points(), &spline, world_scale, collapse, max_coord)
}

/// [`classify_control`] of a spline already in the `target` plane, collapsing, at the scale
/// of the target's origin.
///
/// # Errors
///
/// As [`classify_control`].
pub fn classify_control_at_plane(
    target: &Frame,
    curve: &NurbsCurve<2>,
    max_coord: f64,
) -> Result<SketchImage, SketchProjectionError> {
    classify_control(
        ControlSpline::Curve(curve),
        origin_length(target),
        true,
        max_coord,
    )
}

/// `spline` of the `source` plane projected onto the `target` plane: its control points
/// projected ([`project_points`]), then [`classify_control`] at the [`projection_scale`].
///
/// # Errors
///
/// As [`classify_control`].
pub fn project_control(
    source: &Frame,
    target: &Frame,
    spline: ControlSpline<'_>,
    collapse: bool,
    max_coord: f64,
) -> Result<SketchImage, SketchProjectionError> {
    let points = spline.points();
    let scale = projection_scale(source, target, &points);
    classify(
        &project_points(source, target, &points),
        &spline,
        scale,
        collapse,
        max_coord,
    )
}

/// Cubic Bézier `pieces` of the `source` plane projected onto the `target` plane, each as
/// [`project_control`] (uniform, degree 3), linear images joined ([`coalesce_linear`]).
///
/// # Errors
///
/// As [`classify_control`].
pub fn project_beziers(
    source: &Frame,
    target: &Frame,
    pieces: &[[Point2; 4]],
    collapse: bool,
    max_coord: f64,
) -> Result<Vec<SketchImage>, SketchProjectionError> {
    let out = pieces
        .iter()
        .map(|piece| {
            project_control(
                source,
                target,
                ControlSpline::Uniform {
                    points: piece,
                    degree: 3,
                },
                collapse,
                max_coord,
            )
        })
        .collect::<Result<_, _>>()?;
    Ok(coalesce_linear(out))
}

/// The fit spline through `points` of the `source` plane projected onto the `target` plane:
/// its control splines of at most `limit` controls
/// ([`fit_splines`](crate::control_spline::fit_splines)) each projected and classified at
/// the scale of the fit points, linear images joined ([`coalesce_linear`]).
///
/// # Errors
///
/// As [`fit_splines`](crate::control_spline::fit_splines) and [`classify_control`].
pub fn project_fit(
    source: &Frame,
    target: &Frame,
    points: &[Point2],
    closure: Closure,
    limit: usize,
    collapse: bool,
    max_coord: f64,
) -> Result<Vec<SketchImage>, SketchProjectionError> {
    let scale = projection_scale(source, target, points);
    let out = fit_splines(points, closure, limit)?
        .iter()
        .map(|s| {
            let spline = ControlSpline::Curve(s);
            let projected = project_points(source, target, &spline.points());
            classify(&projected, &spline, scale, collapse, max_coord)
        })
        .collect::<Result<_, _>>()?;
    Ok(coalesce_linear(out))
}

/// A polynomial spline of degree 2 or more without the copies of its interior knots it
/// loses within `EFF_ZERO (1 + extent)` per copy (module notes), its ends as they were;
/// `None` when it loses none (or is rational with unequal weights, or a polyline).
fn merge_joints(curve: &NurbsCurve<2>) -> Option<NurbsCurve<2>> {
    if curve.degree() < 2 || curve.weights().is_some_and(|w| w.iter().any(|&w| w != 1.0)) {
        return None;
    }
    let points = curve.points();
    let polynomial = NurbsCurve::new(curve.knot_vector().clone(), points.to_vec(), None).ok()?;
    let extent = (0..2)
        .map(|k| {
            let (lo, hi) = points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                    let x = p.get(k).copied().unwrap_or(0.0);
                    (a.min(x), b.max(x))
                });
            (hi - lo).next_up()
        })
        .fold(0.0_f64, f64::max);
    let tol = (EFF_ZERO * (1.0 + extent).next_up()).next_up();
    if !tol.is_finite() {
        return None;
    }
    let (lo, hi) = curve.knot_vector().ends();
    let interior: Vec<(f64, usize)> = curve
        .knot_vector()
        .breakpoints()
        .filter(|&(u, _)| lo < u && u < hi)
        .collect();
    let mut merged = polynomial;
    for (u, copies) in interior {
        let budget = (tol * copies as f64).next_up();
        if let Ok(r) = merged.remove_knot(u, copies, budget)
            && r.removed > 0
        {
            merged = r.curve;
        }
    }
    if merged.points().len() == points.len() {
        return None;
    }
    let mut kept = merged.points().to_vec();
    if let (Some(a), Some(&b)) = (kept.first_mut(), points.first()) {
        *a = b;
    }
    if let (Some(a), Some(&b)) = (kept.last_mut(), points.last()) {
        *a = b;
    }
    NurbsCurve::new(merged.knot_vector().clone(), kept, None).ok()
}

/// Native `pieces` already in the `target` plane, classified: a control spline with its
/// joints merged (module notes), cut to `limit` controls
/// ([`split_to_limit`](crate::control_spline::split_to_limit)) and each piece
/// [`classify_control_at_plane`]; a line as [`line_or_point`]; a cubic or Bézier as a
/// uniform control spline, collapsing; any other piece as it is. Linear images are joined
/// ([`coalesce_linear`]).
///
/// # Errors
///
/// [`ControlError::Degree`] for a spline of degree above [`MAX_BEZIER_DEGREE`]; those of
/// the split and of [`classify_control`].
pub fn classify_pieces(
    target: &Frame,
    pieces: &[SketchPiece],
    limit: usize,
    max_coord: f64,
) -> Result<Vec<SketchImage>, SketchProjectionError> {
    let scale = origin_length(target);
    let mut out = Vec::new();
    for piece in pieces {
        match piece {
            SketchPiece::Spline(s) => {
                let degree = s.degree();
                if !(1..=MAX_BEZIER_DEGREE).contains(&degree) {
                    return Err(ControlError::Degree { degree }.into());
                }
                let merged = merge_joints(s);
                for p in split_to_limit(merged.as_ref().unwrap_or(s), limit)? {
                    out.push(classify_control_at_plane(target, &p, max_coord)?);
                }
            }
            SketchPiece::Seg(Seg2::Line { a, b }) => out.push(line_or_point(*a, *b)),
            SketchPiece::Seg(Seg2::Cubic { p0, p1, p2, p3 }) => out.push(classify_control(
                ControlSpline::Uniform {
                    points: &[*p0, *p1, *p2, *p3],
                    degree: 3,
                },
                scale,
                true,
                max_coord,
            )?),
            SketchPiece::Seg(Seg2::Bezier(b)) => out.push(classify_control(
                ControlSpline::Uniform {
                    points: b.controls(),
                    degree: b.degree(),
                },
                scale,
                true,
                max_coord,
            )?),
            SketchPiece::Seg(s) => out.push(SketchImage::Segment(*s)),
        }
    }
    Ok(coalesce_linear(out))
}

/// Whether `arcs` are one chain of arcs on one circle: the same centre and radius, each
/// starting where the one before ends (to `64 eps tau` of angle), all turning one way, at
/// most a full turn in all. Two arcs over the same half turn sum to a full turn but cover
/// only half the circle.
#[must_use]
pub fn one_arc_chain(arcs: &[Seg2]) -> bool {
    let tau = core::f64::consts::TAU;
    let roundoff = f64::EPSILON * 64.0 * tau;
    let mut first: Option<(Point2, f64, f64)> = None;
    let mut end = 0.0;
    let mut total = 0.0_f64;
    for arc in arcs {
        let Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } = *arc
        else {
            return false;
        };
        if !(start.is_finite() && sweep.is_finite() && sweep != 0.0) {
            return false;
        }
        match first {
            None => first = Some((centre, radius, sweep.signum())),
            Some((c, r, turn)) => {
                let gap = (start - end).rem_euclid(tau);
                if centre != c
                    || radius != r
                    || sweep.signum() != turn
                    || gap.min(tau - gap) > roundoff
                {
                    return false;
                }
            }
        }
        end = start + sweep;
        total += sweep;
    }
    first.is_some() && total.abs() <= tau + roundoff
}

/// Certified circular `arcs` of the `source` plane, [`one_arc_chain`], projected onto the
/// `target` plane: a full turn seen at an angle as its [`SketchImage::Ellipse`]; otherwise
/// each arc in up to eight equal pieces of at most a quarter turn, each the rational
/// quadratic of its ends and apex (weight `cos` of half its sweep) projected and classified
/// ([`classify_control`], collapsing, at the planes' origins' scale), kept as a
/// [`Seg2::Conic`] when it stays a spline with its three points more than [`MIN_LENGTH`]
/// apart. Linear images are joined ([`coalesce_linear`]). Only the arcs' centre, radius and
/// sweep decide the result. `None` when `arcs` are not one chain.
///
/// # Errors
///
/// As [`classify_control`].
pub fn project_arcs(
    source: &Frame,
    target: &Frame,
    arcs: &[Seg2],
    max_coord: f64,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    if !one_arc_chain(arcs) {
        return Ok(None);
    }
    let arcs: Vec<(Point2, f64, f64, f64)> = arcs
        .iter()
        .filter_map(|a| match *a {
            Seg2::Arc {
                centre,
                radius,
                start,
                sweep,
            } => Some((centre, radius, start, sweep)),
            _ => None,
        })
        .collect();
    let Some(&(c, r, _, _)) = arcs.first() else {
        return Ok(None);
    };
    let sweep: f64 = arcs.iter().map(|a| a.3).sum();
    let (ns, nt) = (Vec3::from(source.z()), Vec3::from(target.z()));
    let cosang = ns.dot(nt).abs().min(1.0);
    if arcs.iter().all(|a| a.0 == c && a.1 == r)
        && (sweep.abs() - core::f64::consts::TAU).abs() <= f64::EPSILON * 64.0
        && r * cosang > 1e-9
    {
        let world = on_plane(source, c);
        let cross = ns.cross(nt);
        let len = cross.length();
        let major = if len > 0.0 && len.is_finite() {
            cross * (1.0 / len)
        } else {
            Vec3::from(source.x())
        };
        return Ok(Some(vec![SketchImage::Ellipse {
            centre: in_plane(target, world),
            major: in_plane(target, world + major * r),
            minor: r * cosang,
        }]));
    }
    let scale = origin_length(source) + origin_length(target);
    let mut out = Vec::new();
    for (centre, radius, start, sweep) in arcs {
        if !radius.is_finite() {
            return Err(SketchProjectionError::OutOfRange);
        }
        // `sweep` is finite and at most a turn (`one_arc_chain`): 1 to 4 pieces.
        let count = (sweep.abs() / core::f64::consts::FRAC_PI_2)
            .ceil()
            .clamp(1.0, 8.0) as u32;
        let step = sweep / f64::from(count);
        let w = fmath::cos(step / 2.0);
        let at = |angle: f64, size: f64| {
            in_plane(
                target,
                on_plane(
                    source,
                    centre + Vec2::new(fmath::cos(angle), fmath::sin(angle)) * size,
                ),
            )
        };
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
        for i in 0..count {
            let a = start + step * f64::from(i);
            let b = start + step * f64::from(i + 1);
            let points = [at(a, radius), at((a + b) / 2.0, radius / w), at(b, radius)];
            let raw = points.iter().map(|p| [p.x, p.y]).collect();
            // The weights make the curve; the points are checked before it is built.
            let representable = points.iter().all(|p| {
                p.x.is_finite() && p.y.is_finite() && p.x.abs() < max_coord && p.y.abs() < max_coord
            });
            if !representable {
                return Err(SketchProjectionError::OutOfRange);
            }
            let piece = NurbsCurve::new(knots.clone(), raw, Some(vec![1.0, w, 1.0]))?;
            let g = classify_control(ControlSpline::Curve(&piece), scale, true, max_coord)?;
            let [pa, apex, pb] = points;
            let apart = pa.distance(apex) > MIN_LENGTH
                && pa.distance(pb) > MIN_LENGTH
                && apex.distance(pb) > MIN_LENGTH;
            if matches!(g, SketchImage::Spline { .. }) && apart {
                out.push(SketchImage::Segment(Seg2::Conic {
                    a: pa,
                    apex,
                    b: pb,
                    w,
                }));
            } else {
                out.push(g);
            }
        }
    }
    Ok(Some(coalesce_linear(out)))
}

/// `curve` cut exactly, in order along it, at the interior knot nearest each of `at` that
/// passes within `rel (1 + extent)` of it, `extent` the larger spread of its control points
/// along x or y (its size, which a move leaves alone); a point that near an end of `curve`
/// cuts nothing. Each piece is the curve over its span ([`NurbsCurve::split`]): its own
/// controls, weights and parameter. A saved sketch can hold a projected edge as pieces that a
/// fresh projection gives as one spline ([`classify_pieces`] merges its joints); its pieces
/// are named from outside (a profile's loop), and it keeps them cut where they met, or at the
/// knot nearest that after the edge moved. `None` when no point of `at` cuts it.
///
/// The pin's `spline_projection::split_planar_at` (behind ops `split_spline_at`).
///
/// # Errors
///
/// [`ControlError::Roundoff`] for a `rel` not finite and positive; [`ControlError::Nurbs`]
/// from a split.
pub fn split_spline_at(
    curve: &NurbsCurve<2>,
    at: &[Point2],
    rel: f64,
) -> Result<Option<Vec<NurbsCurve<2>>>, ControlError> {
    if !(rel.is_finite() && rel > 0.0) {
        return Err(ControlError::Roundoff);
    }
    let spread = |pick: fn(&[f64; 2]) -> f64| {
        let (lo, hi) = curve
            .points()
            .iter()
            .map(pick)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                (lo.min(v), hi.max(v))
            });
        hi - lo
    };
    let tol = rel * (1.0 + spread(|&[x, _]| x).max(spread(|&[_, y]| y)));
    let domain = curve.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let point = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let (Some(&first), Some(&last)) = (curve.points().first(), curve.points().last()) else {
        return Ok(None);
    };
    let (first, last) = (point(first), point(last));
    // Each distinct interior knot with the curve's point there, from the span ending at it.
    let mut knot_points: Vec<(f64, Point2)> = Vec::new();
    for (u, _) in curve.knot_vector().breakpoints() {
        if u <= lo || u >= hi {
            continue;
        }
        knot_points.push((u, point(curve.point(u, Approach::Below)?)));
    }
    let mut cuts: Vec<f64> = at
        .iter()
        .filter(|q| q.distance(first) > tol && q.distance(last) > tol)
        .filter_map(|q| {
            knot_points
                .iter()
                .map(|&(u, p)| (u, q.distance(p)))
                .filter(|&(_, d)| d <= tol)
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(u, _)| u)
        })
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    if cuts.is_empty() {
        return Ok(None);
    }
    let mut pieces = Vec::with_capacity(cuts.len() + 1);
    let mut rest = curve.clone();
    for u in cuts {
        let (head, tail) = rest.split(u)?;
        pieces.push(head);
        rest = tail;
    }
    pieces.push(rest);
    Ok(Some(pieces))
}
