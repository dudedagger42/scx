// Written for solidcorex. Apache-2.0.
//! The exact pcurve of a curve lying on a surface (research 63 D10, §4.11): the 2-D curve in
//! the surface's uv (D13) whose image is the curve, at the curve's own parameter.
//!
//! [`pcurve_of`] gives a closed form where one exists and refuses with a typed
//! [`PcurveError`] otherwise; it never fits or approximates (that is the writer's, BR9).
//! Every answer is checked by lifting: at sample parameters across the interval, the
//! surface's point at the pcurve's point lies within the tolerance of the curve's point.
//!
//! | curve on surface | pcurve |
//! |---|---|
//! | line, circle, ellipse, parabola, hyperbola, NURBS curve on a plane | [`Line2`], [`Circle2`], [`Ellipse2`], [`Parabola2`], [`Hyperbola2`], the NURBS curve through the plane's affine uv |
//! | line along a cylinder's or cone's ruling | [`Line2`]: `u` fixed, `v` the height, affine in `t` |
//! | circle about the axis of a cylinder, cone, sphere or torus (a parallel) | [`AngleLine2`] in `u`, `v` fixed |
//! | ellipse on a cylinder (a plane's oblique section, centre on the axis) | [`AngleWave2`]: `u` the azimuth's arc parameter, `v` a sinusoid in `t` |
//! | sphere's great circle through the poles (a meridian), on one side of them | [`AngleLine2`] in `v`, `u` fixed |
//! | torus's tube circle (a meridian) | [`AngleLine2`] in `v`, `u` fixed |
//! | meridian over an interval that crosses a pole | [`PcurveError::CrossesPole`]: split it there |
//! | any other curve on a cylinder, cone, sphere or torus (a tilted circle on a sphere, a cone's conic section) | [`OnChart`]: the curve through the surface's chart inverse, at its own parameter (73 SM1) |
//! | such a curve through a pole or a cone's apex inside the interval | [`PcurveError::CrossesPole`]: split it there |
//! | such a curve whose certified axis or band check (interval subdivision) can neither pass nor fail | [`PcurveError::Undecided`] |
//! | such a curve meeting the axis at an end, or whose angle spans a band half a period wide or more about the straight line between its ends' | [`PcurveError::NoClosedForm`] |
//! | a curve within the tolerance of a NURBS surface's iso curve at every parameter (certified: a side row, or an iso inside the domain) on that surface | [`Line2`]: `t -> (f, t)` or `(t, f)`, at the surface's own parameter |
//! | any other curve on a NURBS surface | [`PcurveError::NoClosedForm`] |
//! | a NURBS curve within the tolerance of a procedural surface's net iso curve (a screw wall's row), as it runs or reversed, lifting onto it through the definition | [`Line2`] on the net's uv, which is the surface's: `t -> (t, f)`, or `(-t, f)` reversed |
//!
//! A circle is tried as a parallel or a meridian when its axis and centre are within
//! `1e-6` (relative) of that configuration, an ellipse on a cylinder as a section when its
//! centre is within `1e-6` of the axis; the lifting check then decides, so a curve near
//! one but not in it is [`PcurveError::Inexact`] and one far from all is
//! [`PcurveError::NoClosedForm`].
//!
//! The period window (07 §3 rule 5): where a direction is periodic, the pcurve's coordinate
//! at the interval's start lies in the surface's base window `[base, base + period)`. A face
//! whose trims use another window shifts the pcurve by whole periods.
//!
//! The pin (`eval/pcurve.rs`, `On::exact`) builds the same forms as degree-1 splines
//! between the interval's end points, in a uv whose angle directions are radians; there a
//! parallel or a meridian is affine in the circle's angle. Here the kinds are kept (a line
//! stays a [`Line2`], a circle a [`Circle2`]) in the NURBS uv, whose angle directions are
//! arc parameters (63 D13), so a parallel or a meridian is an [`AngleLine2`] at the
//! circle's own parameter. The pin also lets a sphere's meridian run past a pole (latitude
//! beyond `pi/2`); here that is [`PcurveError::CrossesPole`] (63 §4.11).
//!
//! The pin refuses an ellipse on a cylinder in `eval/pcurve.rs`; its drop of the curve
//! onto the surface (WR-680, `cylinder_section.rs`) builds a rational spline in the
//! azimuth, not in the ellipse's parameter. Here the pcurve keeps the edge's parameter,
//! which needs the sinusoid in `v`: an [`AngleWave2`] (63 §4.14).

use core::fmt;
use std::sync::Arc;

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::arcs::Arcs;
use scx_curve::{
    AngleAxis, AngleLine2, AngleWave2, Chart, Circle, Circle2, Curve, Curve2, Ellipse, Ellipse2,
    Hyperbola2, Line2, OnChart, Parabola2,
};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame2, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::chart_check::{Verdict, certify};
use crate::common::Axes;
use crate::invert::Closest;
use crate::{Cone, Plane, Pole, Surface};

/// The parameters the lifting check samples, ends included.
const SAMPLES: usize = 9;

/// How near (relative: an angle in radians, an offset over the circle's radius) a circle's
/// axis and centre must be to a parallel's or a meridian's for that closed form to be
/// tried. It only picks the candidate; the lifting check at the tolerance decides.
const NEAR: f64 = 1e-6;

/// The samples [`on_chart`] unwraps the angle across, ends included.
pub(crate) const DENSE: usize = 64;

/// How many times [`on_chart`] may halve a step that turns too fast (near the axis).
const MAX_HALVINGS: usize = 40;

/// Golden-section steps for the nearest approach to the axis: `0.618^120` of the bracket.
const GOLDEN_STEPS: usize = 120;

/// Slack, in radians, for a meridian's end at a pole: the end's latitude is a rounded
/// `atan2`, so a half meridian from pole to pole may reach a few ulps past `pi/2`.
const POLE_SLACK: f64 = 1e-14;

/// How far, in radians of the circle's angle, a meridian's end parameter may sit from the
/// pole it was read at: [`POLE_SLACK`] for the `atan2`, and the angle a rounding of the
/// circle's points subtends. An end parameter is the inverse of a point (a vertex, an end
/// of a cut) stored to `eps` of its coordinates, so it carries `eps (|o| + r) / r` radians
/// whatever was done to it (research 74 §83): a sphere a million millimetres out reads its seam's
/// ends ~1e-11 past its poles, where the same sphere at the origin reads them within ulps.
/// The factor 4 covers the point's and the centre's rounding on each axis.
fn pole_rounding(c: &Circle) -> f64 {
    let r = c.radius().mm();
    let far = c.frame().origin().to_vec().length() + r;
    POLE_SLACK + 4.0 * f64::EPSILON * far / r
}

/// A curve kind, as an error names it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum CurveKind {
    /// A line.
    Line,
    /// A circle.
    Circle,
    /// An ellipse.
    Ellipse,
    /// A parabola.
    Parabola,
    /// A hyperbola's branch.
    Hyperbola,
    /// A NURBS curve.
    Nurbs,
    /// A kind `scx-curve` gained after this crate was written (its `Curve` is
    /// non-exhaustive).
    Other,
}

impl CurveKind {
    /// The kind of `c`.
    #[must_use]
    pub const fn of(c: &Curve) -> Self {
        match c {
            Curve::Line(_) => Self::Line,
            Curve::Circle(_) => Self::Circle,
            Curve::Ellipse(_) => Self::Ellipse,
            Curve::Parabola(_) => Self::Parabola,
            Curve::Hyperbola(_) => Self::Hyperbola,
            Curve::Nurbs(_) => Self::Nurbs,
            _ => Self::Other,
        }
    }
}

/// A surface kind, as an error names it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SurfaceKind {
    /// A plane.
    Plane,
    /// A cylinder.
    Cylinder,
    /// A cone.
    Cone,
    /// A sphere.
    Sphere,
    /// A torus.
    Torus,
    /// A NURBS surface.
    Nurbs,
    /// A procedural surface (a revolution or an extrusion).
    Procedural,
}

impl SurfaceKind {
    /// The kind of `s`.
    #[must_use]
    pub const fn of(s: &Surface) -> Self {
        match s {
            Surface::Plane(_) => Self::Plane,
            Surface::Cylinder(_) => Self::Cylinder,
            Surface::Cone(_) => Self::Cone,
            Surface::Sphere(_) => Self::Sphere,
            Surface::Torus(_) => Self::Torus,
            Surface::Nurbs(_) => Self::Nurbs,
            Surface::Procedural(_) => Self::Procedural,
        }
    }
}

/// Why a curve has no exact pcurve here.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PcurveError {
    /// The interval is a single parameter: no pcurve has an empty domain.
    EmptyInterval {
        /// The parameter.
        at: f64,
    },
    /// The curve leaves the surface: at `at` it is `miss` from it, more than the tolerance.
    NotOnSurface {
        /// The curve's parameter.
        at: f64,
        /// The distance from the surface, in mm.
        miss: f64,
    },
    /// The curve lies on the surface, but the pair has no closed-form pcurve here (a circle
    /// on a cylinder that is not about its axis, any curve on a NURBS surface): the writer
    /// fits one (63 D10, BR9).
    NoClosedForm {
        /// The curve's kind.
        curve: CurveKind,
        /// The surface's kind.
        surface: SurfaceKind,
    },
    /// The curve lies on the surface near a configuration with a closed form, but not in
    /// it: the closed form misses the curve at `at` by `miss`, more than the tolerance
    /// (a circle tilted off a plane by less than the tolerance over its radius).
    Inexact {
        /// The curve's parameter.
        at: f64,
        /// The distance between the curve and the lifted closed form, in mm.
        miss: f64,
    },
    /// The curve passes the surface's axis at `at`, inside the interval (a sphere's pole,
    /// a cone's apex: a meridian, or any curve through the chart): there `u` jumps, so no one
    /// pcurve covers the interval. The caller splits the edge at `at`.
    CrossesPole {
        /// The curve's parameter at the pole.
        at: f64,
    },
    /// A curve through the chart ([`OnChart`]) whose sampled checks passed, but whose
    /// certified [`Check`], by interval subdivision, could neither prove nor refute near `at`: it runs within
    /// rounding of the tolerance from the axis, or of half a period from the reference
    /// line, or the walk's box budget ran out. Never a pass (73 §21).
    Undecided {
        /// The parameter where the walk stood.
        at: f64,
        /// Which check was undecided.
        check: Check,
    },
}

/// A certified check on a curve through the chart (73 §21).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Check {
    /// The curve stays farther than the tolerance from the surface's axis (its poles, its
    /// apex).
    Axis,
    /// Each periodic coordinate's continuous lift stays under half a period from the
    /// reference line `OnChart` lifts by.
    Band,
}

impl PcurveError {
    /// The error's kind: [`ErrorKind::Refused`] for the interval, the tolerance, a curve
    /// off the surface and a meridian across a pole, [`ErrorKind::Unsupported`] for a pair
    /// with no closed form.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::EmptyInterval { .. } | Self::NotOnSurface { .. } | Self::CrossesPole { .. } => {
                ErrorKind::Refused
            }
            Self::NoClosedForm { .. } | Self::Inexact { .. } | Self::Undecided { .. } => {
                ErrorKind::Unsupported
            }
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::EmptyInterval { .. } => "pcurve_interval_empty",
            Self::NotOnSurface { .. } => "pcurve_not_on_surface",
            Self::NoClosedForm { .. } => "pcurve_no_closed_form",
            Self::Inexact { .. } => "pcurve_inexact",
            Self::CrossesPole { .. } => "pcurve_crosses_pole",
            Self::Undecided { .. } => "pcurve_undecided",
        }
    }
}

impl fmt::Display for CurveKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Line => "line",
            Self::Circle => "circle",
            Self::Ellipse => "ellipse",
            Self::Parabola => "parabola",
            Self::Hyperbola => "hyperbola",
            Self::Nurbs => "NURBS curve",
            Self::Other => "curve",
        })
    }
}

impl fmt::Display for SurfaceKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Plane => "plane",
            Self::Cylinder => "cylinder",
            Self::Cone => "cone",
            Self::Sphere => "sphere",
            Self::Torus => "torus",
            Self::Nurbs => "NURBS surface",
            Self::Procedural => "procedural surface",
        })
    }
}

impl fmt::Display for PcurveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::EmptyInterval { at } => write!(f, "the interval is the single parameter {at}"),
            Self::NotOnSurface { at, miss } => {
                write!(f, "the curve leaves the surface: {miss} from it at {at}")
            }
            Self::NoClosedForm { curve, surface } => {
                write!(f, "no exact pcurve of this {curve} on a {surface}")
            }
            Self::Inexact { at, miss } => write!(
                f,
                "the closed form misses the curve by {miss} at {at}: the curve is near a \
                 configuration with an exact pcurve but not in it"
            ),
            Self::CrossesPole { at } => {
                write!(
                    f,
                    "the meridian crosses a pole at {at}: split the curve there"
                )
            }
            Self::Undecided { at, check } => write!(
                f,
                "the curve's {} check could not be decided near {at}",
                match check {
                    Check::Axis => "axis",
                    Check::Band => "lift band",
                }
            ),
        }
    }
}

impl std::error::Error for PcurveError {}

/// The exact pcurve of `curve` on `surface` over `over`: the 2-D curve `p` in the
/// surface's uv with `surface.point(p.point(t))` on `curve.point(t)` for every `t` in
/// `over` (the same parameter), within `res.approx()`, the distance a fitted entity may
/// stand from the one it stands for. A `Resolution` is above zero and finite, so the
/// tolerance needs no refusal.
///
/// # Errors
///
/// [`PcurveError::EmptyInterval`] for the interval;
/// [`PcurveError::NotOnSurface`] when a sample of the curve is more than `res.approx()` from the
/// surface, at the sample farthest from it; [`PcurveError::NoClosedForm`] for a pair with no closed form here (see the
/// module's table); [`PcurveError::CrossesPole`] for a meridian across a pole;
/// [`PcurveError::Inexact`] when the closed form fails the lifting check;
/// [`PcurveError::Undecided`] when a curve through the chart passes the sampled checks but
/// not their certified forms.
pub fn pcurve_of(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
) -> Result<Curve2, PcurveError> {
    pcurve_standing(curve, surface, over, res).map(|(pc, _)| pc)
}

/// The exact pcurve over `over` of a circle that is the iso curve of the NURBS `surface`
/// through `at`, as [`pcurve_of`]'s of one at a side of the domain: the caller has a point of
/// the circle's, and no other is sought. `None` where the circle is no such iso curve within
/// `res.approx()`, and for another curve or surface.
///
/// The iso may run over several quadratic spans (row `PF995`: a round's B-spline image over a
/// face box a fitted end curve widens by a sliver past the quarter, a sliver span at each
/// side): the span of the iso that holds `at` is read as the one arc, and the circle's
/// interval must lie on that span's arc.
#[must_use]
pub fn pcurve_through(
    curve: &Curve,
    surface: &Surface,
    at: Point2,
    over: Extent1d,
    res: Resolution,
) -> Option<Curve2> {
    let (Curve::Circle(c), Surface::Nurbs(s)) = (curve, surface) else {
        return None;
    };
    let tol = res.approx().mm();
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    [(ParamAxis::U, at.x, at.y), (ParamAxis::V, at.y, at.x)]
        .into_iter()
        .filter(|&(axis, _, _)| s.knot_vector(other(axis)).degree() == 2)
        .find_map(|(axis, f, along)| {
            let iso = span_at(&s.iso(axis, f).ok()?, along)?;
            let (&[p0, p1, p2], &[w0, w1, w2]) = (iso.points(), iso.weights()?) else {
                return None;
            };
            let net = (&[p0, p1, p2], &[w0, w1, w2]);
            let pc = arc_pcurve(c, net, iso.knot_vector(), (axis, f), over, tol)?;
            lifted(&pc, curve, surface, &ts, &points, tol).ok()?;
            Some(pc)
        })
}

/// The span of `iso` that holds the parameter `at`, on the same parameter
/// ([`NurbsCurve::trimmed`] to its breakpoints, which inserts nothing where they are full
/// knots): the last span for `at` at or past the domain's end, the first before its start.
fn span_at(iso: &NurbsCurve<3>, at: f64) -> Option<NurbsCurve<3>> {
    let breaks: Vec<f64> = iso.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let i = breaks
        .partition_point(|&k| k <= at)
        .clamp(1, breaks.len().checked_sub(1)?);
    let (&lo, &hi) = (breaks.get(i - 1)?, breaks.get(i)?);
    iso.trimmed(Extent1d::new(lo, hi)?).ok()
}

/// How a pcurve [`pcurve_standing`] gives stands to its curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Standing {
    /// On it at every sample, to the rounding of the points compared.
    Exact,
    /// Off it at a sample by more than rounding, within `res.approx()`: the form is of a
    /// curve near this one. How far off it is everywhere is the caller's to certify
    /// ([`pcurve_edge_gap`](crate::pcurve_edge_gap)).
    Near,
}

/// [`pcurve_of`]'s pcurve, and whether its lifting check found it on the curve to rounding.
///
/// # Errors
///
/// As [`pcurve_of`].
pub fn pcurve_standing(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
) -> Result<(Curve2, Standing), PcurveError> {
    let tol = res.approx().mm();
    if over.min() >= over.max() {
        return Err(PcurveError::EmptyInterval { at: over.min() });
    }
    let no_form = PcurveError::NoClosedForm {
        curve: CurveKind::of(curve),
        surface: SurfaceKind::of(surface),
    };
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    if let (Curve::Nurbs(c), Surface::Nurbs(s)) = (curve, surface) {
        let pc = iso_line(c, s, points[0], over, tol).ok_or(no_form)?;
        let fit = lifted(&pc, curve, surface, &ts, &points, tol)?;
        return Ok((pc, fit));
    }
    // A circle that is a NURBS face's iso curve, a single rational quadratic arc of the
    // face's own (the sweep of a conic): the exact angle line through that arc's map, in
    // the circle's own angle (row `PF500`). Where it does not hold, the fit takes it, as
    // before.
    if let (Curve::Circle(c), Surface::Nurbs(s)) = (curve, surface)
        && let Some(pc) = conic_iso(c, s, over, tol)
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    // A NURBS curve on a procedural surface's net iso curve (a screw wall's row, which the
    // closed form of a wall and a coaxial cylinder gives): that line, when it lifts onto the
    // curve through the definition; otherwise no closed form, as before.
    if let (Curve::Nurbs(c), Surface::Procedural(s)) = (curve, surface)
        && let Some(pc) = iso_line(c, s.net(), points[0], over, tol)
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    for (i, (&t, &p)) in ts.iter().zip(&points).enumerate() {
        let miss = distance(surface, p).ok_or(no_form)?;
        // NaN refuses (07 §6 rule 5).
        if miss.is_nan() || miss > tol {
            return Err(worst_miss(surface, &ts, &points, i, t, miss));
        }
    }
    let pc = match closed_form(curve, surface, &points, over)? {
        Some(pc) => pc,
        None => on_chart(curve, surface, over, tol)?.ok_or(no_form)?,
    };
    let fit = lifted(&pc, curve, surface, &ts, &points, tol)?;
    Ok((pc, fit))
}

/// The lifting check of `pc` against `curve`'s `points` at `ts`: [`PcurveError::Inexact`] at
/// the first sample off by more than `tol`.
fn lifted(
    pc: &Curve2,
    curve: &Curve,
    surface: &Surface,
    ts: &[f64; SAMPLES],
    points: &[Point3; SAMPLES],
    tol: f64,
) -> Result<Standing, PcurveError> {
    let mut worst = 0.0_f64;
    for (&t, &p) in ts.iter().zip(points) {
        let miss = (surface.point(pc.point(t)) - p).length();
        if miss.is_nan() || miss > tol {
            return Err(PcurveError::Inexact { at: t, miss });
        }
        worst = worst.max(miss);
    }
    Ok(if worst <= lift_rounding(curve, surface, points) {
        Standing::Exact
    } else {
        Standing::Near
    })
}

/// Whether `pc` is `curve`'s own projection onto `plane`, bit for bit as [`pcurve_of`] makes it.
#[must_use]
pub fn is_projection(curve: &Curve, pc: &Curve2, plane: &Plane) -> bool {
    on_plane(curve, plane).as_ref() == Some(pc)
}

/// How far a spline `curve` stands from `pc`'s image on `plane` over `over`, at most, where
/// `pc` is the curve's own projection as [`pcurve_of`] makes it; `None` for any other pcurve,
/// or a curve that is no spline with positive weights. The gap is then the curve's height
/// over the plane, and each span lies in the hull of its own control points.
#[must_use]
pub fn spline_off_plane(
    curve: &Curve,
    pc: &Curve2,
    plane: &Plane,
    over: Extent1d,
) -> Option<Length> {
    let Curve::Nurbs(c) = curve else {
        return None;
    };
    if !is_projection(curve, pc, plane) || c.weights().is_some_and(|w| !w.iter().all(|w| *w > 0.0))
    {
        return None;
    }
    let (o, z) = (plane.frame().origin(), *plane.frame().z());
    let (knots, p) = (c.knots(), c.degree());
    let (mut far, mut size) = (0.0_f64, o.x.abs().max(o.y.abs()).max(o.z.abs()));
    let mut seen = false;
    for (k, w) in knots.windows(2).enumerate() {
        let &[a, b] = w else {
            continue;
        };
        if !(a < b && b > over.min() && a < over.max()) {
            continue;
        }
        for q in c.points().get(k.checked_sub(p)?..=k)? {
            seen = true;
            far = far.max((Point3::new(q[0], q[1], q[2]) - o).dot(z).abs());
            size = q.iter().fold(size, |m, x| m.max(x.abs()));
        }
    }
    // The height's own rounding and that of the plane's axes.
    let upper = far + gamma(64) * size;
    (seen && upper.is_finite()).then(|| Length::from_mm(upper))
}

/// How a pcurve its caller already holds stands to `curve` over `over`, by the samples
/// [`pcurve_standing`] takes. A miss that is not a number is [`Standing::Near`].
#[must_use]
pub fn standing_of(pc: &Curve2, curve: &Curve, surface: &Surface, over: Extent1d) -> Standing {
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    lifted(pc, curve, surface, &ts, &points, f64::INFINITY).unwrap_or(Standing::Near)
}

/// The rounding of a lifted point less the curve's: `gamma_64` of the largest number either
/// is summed from, the points themselves, the two frames' origins and the steps from them.
/// An evaluation, an inversion and a difference take under 32 steps on those; as many again
/// are for the frames' own construction.
fn lift_rounding(curve: &Curve, surface: &Surface, points: &[Point3; SAMPLES]) -> f64 {
    let big = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let from = |o: Option<Point3>| {
        o.map_or(0.0, |o| {
            points.iter().fold(big(o), |m, &p| m.max((p - o).length()))
        })
    };
    let on_curve = match curve {
        Curve::Line(l) => Some(l.origin()),
        Curve::Circle(c) => Some(c.frame().origin()),
        Curve::Ellipse(c) => Some(c.frame().origin()),
        Curve::Parabola(c) => Some(c.frame().origin()),
        Curve::Hyperbola(c) => Some(c.frame().origin()),
        _ => None,
    };
    let on_surface = match surface {
        Surface::Plane(s) => Some(s.frame().origin()),
        Surface::Cylinder(s) => Some(s.frame().origin()),
        Surface::Cone(s) => Some(s.frame().origin()),
        Surface::Sphere(s) => Some(s.frame().origin()),
        Surface::Torus(s) => Some(s.frame().origin()),
        Surface::Nurbs(_) | Surface::Procedural(_) => None,
    };
    let size = points.iter().fold(0.0_f64, |m, &p| m.max(big(p)));
    gamma(64) * size.max(from(on_curve)).max(from(on_surface))
}

/// The pcurve of `curve`'s closest-point projection onto `surface` over `over`, for a curve
/// that stands off the surface by at most `within`: the 2-D curve `p` with
/// `surface.point(p.point(t))` on the surface's nearest point to `curve.point(t)` for every
/// `t` in `over`, within `res.approx()`. On a curve within `res.approx()` of the surface it
/// is the curve's own pcurve to that tolerance, as [`pcurve_of`] gives it (which a caller
/// tries first: that one is exact). The forms are [`pcurve_of`]'s, which for a curve off
/// the surface are each the projection or miss it: a plane's affine uv is the orthogonal
/// projection, a cylinder's, sphere's or torus's parallel and chart the radial one, while a
/// cone's ruling and chart keep the height and so miss its nearest point by `d tan` of the
/// half-angle at a distance `d` ([`PcurveError::Inexact`] past the tolerance). A closed form
/// that misses the projection gives way to the chart's.
///
/// What it does not bound is the gap `|S(p(t)) - C(t)|` itself, up to `within` plus the
/// tolerance: the caller certifies and records it (`scx_surface::pcurve_edge_gap`).
///
/// # Errors
///
/// As [`pcurve_of`], with [`PcurveError::NotOnSurface`] for a sample farther than
/// `within` (or `res.approx()` where that is larger) from the surface, and
/// [`PcurveError::NoClosedForm`] for a sample whose nearest point is not one (a query on a
/// cylinder's axis, a sphere's centre), where the projection has no value.
pub fn pcurve_of_projection(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
    within: Length,
) -> Result<Curve2, PcurveError> {
    let tol = res.approx().mm();
    let reach = within.mm().max(tol);
    if over.min() >= over.max() {
        return Err(PcurveError::EmptyInterval { at: over.min() });
    }
    let no_form = PcurveError::NoClosedForm {
        curve: CurveKind::of(curve),
        surface: SurfaceKind::of(surface),
    };
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    for (i, (&t, &p)) in ts.iter().zip(&points).enumerate() {
        let miss = distance(surface, p).ok_or(no_form)?;
        // NaN refuses (07 §6 rule 5); `within` NaN gives `reach` the tolerance.
        if miss.is_nan() || miss > reach {
            return Err(worst_miss(surface, &ts, &points, i, t, miss));
        }
    }
    let mut feet = [Point3::ORIGIN; SAMPLES];
    for (f, &p) in feet.iter_mut().zip(&points) {
        *f = nearest(surface, p).ok_or(no_form)?;
    }
    let onto = |pc: &Curve2| {
        for (&t, &f) in ts.iter().zip(&feet) {
            let miss = (surface.point(pc.point(t)) - f).length();
            if miss.is_nan() || miss > tol {
                return Err(PcurveError::Inexact { at: t, miss });
            }
        }
        Ok(())
    };
    let near = || near_form(curve, surface, over, Length::from_mm(reach));
    let form = match closed_form(curve, surface, &points, over) {
        // A meridian past a pole of a sphere the curve stands off: the one ending on it.
        Err(e @ PcurveError::CrossesPole { .. }) => Some(near().ok_or(e)?),
        form => form?,
    };
    let missed = match form {
        Some(pc) => match onto(&pc) {
            Ok(()) => return Ok(pc),
            Err(e) => e,
        },
        None => no_form,
    };
    match on_chart(curve, surface, over, tol)? {
        Some(pc) => onto(&pc).map(|()| pc),
        // Last, a circle off its exact form by more than `NEAR` that the chart cannot
        // carry (a sphere's meridian, which ends on the poles): the near one.
        None => near().ok_or(missed).and_then(|pc| onto(&pc).map(|()| pc)),
    }
}

/// The closed form of a circle standing within `within` (mm) of a surface of revolution
/// but off the circle its fit takes it for by more than `NEAR` allows: a parallel, a
/// sphere's meridian or a torus's tube circle whose axis and centre are within
/// `within / rho` (`rho` the circle's radius) of the surface's, as the exact forms are
/// within `NEAR`. It keeps the circle's parameter, so its image is a circle of the surface
/// near the curve; how near is the caller's to certify (scx-brep's writer gives it to a
/// wrapping face's seam and the uses along it, 75 §13.81b). `None` for other curves and
/// surfaces, and where no such circle is near; a meridian past a pole by at most `near`
/// (radians of latitude) is moved back to end on it, as [`sphere_meridian`] says.
#[must_use]
pub fn near_form(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    within: Length,
) -> Option<Curve2> {
    let Curve::Circle(c) = curve else {
        return None;
    };
    let near = (within.mm() / c.radius().mm()).max(NEAR);
    if !near.is_finite() || over.min() >= over.max() {
        return None;
    }
    let turn = |d: ParamDomain| d.period().map(Arcs::turn);
    match surface {
        Surface::Cylinder(s) => {
            let (axes, u) = (Axes::new(s.frame(), s.sense()), s.domain().u);
            turn(u).and_then(|a| parallel(c, &axes, over, a, u, |h, _| h, near))
        }
        Surface::Cone(s) => {
            let (axes, u) = (Axes::new(s.frame(), s.sense()), s.domain().u);
            turn(u).and_then(|a| parallel(c, &axes, over, a, u, |h, _| h, near))
        }
        Surface::Sphere(s) => {
            let (axes, u) = (Axes::new(s.frame(), s.sense()), s.domain().u);
            let ua = turn(u)?;
            let lat = |h: f64, rho: f64| s.from_step(Point2::new(0.0, fmath::atan2(h, rho))).y;
            parallel(c, &axes, over, ua, u, lat, near)
                .or_else(|| sphere_meridian(c, &axes, over, (ua, u), near, near).ok()?)
        }
        Surface::Torus(s) => {
            let (u, v) = (s.domain().u, s.domain().v);
            let (ua, va) = (turn(u)?, turn(v)?);
            let axes = Axes::new(s.frame(), s.sense());
            let major = s.major().mm();
            let tube = |h: f64, rho: f64| {
                in_window(
                    s.from_step(Point2::new(0.0, fmath::atan2(h, rho - major)))
                        .y,
                    v,
                )
            };
            parallel(c, &axes, over, ua, u, tube, near)
                .or_else(|| tube_circle(c, &axes, major, over, (ua, u), (va, v), near))
        }
        Surface::Plane(_) | Surface::Nurbs(_) | Surface::Procedural(_) => None,
    }
}

/// The surface's one nearest point to `p`, in closed form; `None` for a NURBS surface and
/// where the nearest points are a set (63 §4.2); a pole, where the feet are every `u` at
/// one point, is that point.
fn nearest(surface: &Surface, p: Point3) -> Option<Point3> {
    let closest = match surface {
        Surface::Plane(s) => s.closest(p),
        Surface::Cylinder(s) => s.closest(p),
        Surface::Cone(s) => s.closest(p),
        Surface::Sphere(s) => s.closest(p),
        Surface::Torus(s) => s.closest(p),
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    };
    match closest {
        Closest::One(f) => Some(f.point),
        // A pole (a sphere's, a cone's apex, a horn torus's touch) is one point at every
        // `u`; a circle of feet (a cylinder's or a torus's axis) is not.
        Closest::AlongU { v, .. } => {
            let poles = match surface {
                Surface::Sphere(s) => s.poles().map(Some),
                Surface::Cone(c) => [Some(c.pole()), None],
                Surface::Torus(t) => [t.pole(), None],
                _ => [None, None],
            };
            let at = |p: &Pole| (p.v - v).abs() <= 4.0 * f64::EPSILON * (1.0 + v.abs());
            poles.into_iter().flatten().find(at).map(|p| p.point)
        }
        Closest::AlongV { .. } | Closest::Every { .. } => None,
    }
}

/// [`PcurveError::NotOnSurface`] at the largest miss over the samples from `first` on, the
/// first sample off the surface (`t`, `miss`): a caller that tells a near miss from a far
/// one (BR5's writer, `NeedsFit` against `OffSurface`) must see the far one. A NaN miss is
/// the largest. Only the failure path pays for the rest of the samples.
fn worst_miss(
    surface: &Surface,
    ts: &[f64; SAMPLES],
    points: &[Point3; SAMPLES],
    first: usize,
    t: f64,
    miss: f64,
) -> PcurveError {
    let (mut at, mut worst) = (t, miss);
    for (&t, &p) in ts.iter().zip(points).skip(first + 1) {
        if worst.is_nan() {
            break;
        }
        let miss = distance(surface, p).unwrap_or(f64::NAN);
        if miss.is_nan() || miss > worst {
            (at, worst) = (t, miss);
        }
    }
    PcurveError::NotOnSurface { at, miss: worst }
}

/// `SAMPLES` parameters evenly across `over`, its ends exact.
fn samples(over: Extent1d) -> [f64; SAMPLES] {
    let (lo, hi) = (over.min(), over.max());
    let last = (SAMPLES - 1) as f64;
    core::array::from_fn(|i| match i {
        0 => lo,
        i if i == SAMPLES - 1 => hi,
        i => lo + (hi - lo) * (i as f64 / last),
    })
}

/// The iso line of the NURBS `surface` that `curve`, starting
/// at `start`, is over `over`: `t -> (f, t)` where `curve` is the surface's iso curve at
/// `u = f` ([`NurbsSurface::iso`] along [`ParamAxis::U`]), `t -> (t, f)` at `v = f`;
/// `None` for a curve that is not one.
///
/// The pin's `SmSurface::DropIsoCurve` with its exact ends (#18325, `exact_iso_ends`): a
/// curve that is the surface's iso curve at a side of the domain drops to the exact line on
/// that side. The iso curve keeps the surface's parameter along it, so its point at `t` is
/// the surface point at `(f, t)`. The pin takes the curve for the iso curve when they are
/// equal knot for knot; here, when the certified bound of their distance at every parameter
/// of `over` ([`scx_nurbs::deviation::distance_within`], which reads curves of other knots or
/// degrees exactly) is within `tol`: so a side row of other knots (a straight row of a linear
/// neighbour) is the line too, and so is a curve on a part of the iso's domain (one arc of a
/// loft's section, row `N1c`; the pin trims the iso curve to the interval it compares). Only
/// `over` is read, which both domains must hold: the part the
/// pcurve serves (PF34: an edge on a piece of a long curve read the whole curve, each of a
/// thread's edges the whole helix). A side is tried first; then the
/// `f` of the surface point nearest the curve's start (an iso inside the domain, a
/// trimmed sheet's edge), where the pin's drop takes the start's point inversion too. The
/// inversion is on `surface` itself: for a procedural surface's net that
/// is the net, whose row the curve is, not the definition, which stands off the row by up to
/// the net's bound and so would move `f` off it (row `PF104`).
fn nurbs_iso(
    curve: &NurbsCurve<3>,
    surface: &NurbsSurface<3>,
    start: Point3,
    over: Extent1d,
    tol: f64,
) -> Option<Curve2> {
    let line = |axis: ParamAxis, f: f64| {
        let (origin, dir) = match axis {
            ParamAxis::U => (Point2::new(f, 0.0), Vec2::new(0.0, 1.0)),
            ParamAxis::V => (Point2::new(0.0, f), Vec2::new(1.0, 0.0)),
        };
        Line2::new(origin, dir).ok().map(Curve2::Line)
    };
    // The axes whose iso curve is defined over the whole interval (the other direction's
    // domain holds it), as the curve is.
    let axes: Vec<ParamAxis> = [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .filter(|&axis| {
            let d = surface.knot_vector(other(axis)).domain();
            [d, curve.domain()]
                .iter()
                .all(|d| d.min() <= over.min() && over.max() <= d.max())
        })
        .collect();
    let on = |axis: ParamAxis, f: f64| {
        let iso = surface.iso(axis, f).ok()?;
        let d =
            scx_nurbs::deviation::distance_within(&iso, curve, [over.min(), over.max()]).ok()?;
        (d <= tol).then(|| line(axis, f)).flatten()
    };
    for &axis in &axes {
        let sides = surface.knot_vector(axis).domain();
        match (on(axis, sides.min()), on(axis, sides.max())) {
            // On both sides: the cut of a closed surface. With its period the two are copies of
            // one line, as a cylinder's, and the loop's writer moves a use by whole periods.
            (Some(pc), Some(_)) if surface.period(axis).is_some() => return Some(pc),
            // Without one, the face's loop decides the side, not the curve: left to the fit.
            (Some(_), Some(_)) => return None,
            (Some(pc), None) | (None, Some(pc)) => return Some(pc),
            (None, None) => {}
        }
    }
    if axes.is_empty() {
        return None;
    }
    let foot = crate::nurbs_invert::invert(
        surface,
        start,
        None,
        None,
        &mut Budget::new(ISO_BUDGET),
        &Stop::new(),
    )
    .ok()?
    .into_foot();
    axes.into_iter().find_map(|axis| {
        let f = match axis {
            ParamAxis::U => foot.at.x,
            ParamAxis::V => foot.at.y,
        };
        on(axis, f)
    })
}

/// A circle on a NURBS surface's iso curve that is one standard-form rational quadratic arc
/// (weights `(1, cos(E/2), 1)` in a clamped single span, the conic a sweep gives): the exact
/// pcurve in the circle's own angle `t`, an [`AngleLine2`] on [`Arcs::mobius`] (row `PF500`),
/// else `None`.
///
/// The arc's parameter is not affine in the angle: with `psi` the angle from its middle,
/// `tan(psi / 2) = (2 u - 1) tan(E / 4)` at `u = (s - s0) / (s1 - s0)`, so
/// `s = centre + scale tan(psi / 2)` with `centre = (s0 + s1) / 2` and `scale = (s1 - s0) /
/// (2 tan(E / 4))` (held as [`Arcs::mobius`]'s `span`). That is the line's map, and the other coordinate is the iso's fixed
/// parameter.
///
/// The certificate is by construction and checked: the form is the standard-form arc of
/// the circle itself over the angles of the iso's ends (so its map is exact), and the iso
/// stands within `tol` of that arc at every common parameter, certified by
/// [`scx_nurbs::deviation::distance`] (as [`nurbs_iso`]'s test is); the iso is then the
/// circle with the surface's own parameter, within `tol`, and the line is its pcurve
/// there. The interval has to lie on the arc.
fn conic_iso(
    circle: &Circle,
    surface: &NurbsSurface<3>,
    over: Extent1d,
    tol: f64,
) -> Option<Curve2> {
    let axes: Vec<ParamAxis> = [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .filter(|&a| one_arc(surface, a))
        .collect();
    if axes.is_empty() {
        return None;
    }
    // The row of the net at a side of the domain (the iso curve there, a clamped end), its
    // three points and weights.
    let row = |axis: ParamAxis, hi: bool| -> Option<([[f64; 3]; 3], [f64; 3])> {
        let kv = surface.knot_vector(axis);
        if !kv.is_clamped() {
            return None;
        }
        let i = if hi { kv.point_count() - 1 } else { 0 };
        let (net, w) = (surface.points(), surface.weights()?);
        let at = |k: usize| match axis {
            ParamAxis::U => net.get(i, k).copied().zip(w.get(i, k).copied()),
            ParamAxis::V => net.get(k, i).copied().zip(w.get(k, i).copied()),
        };
        let [(p0, w0), (p1, w1), (p2, w2)] = [at(0)?, at(1)?, at(2)?];
        Some(([p0, p1, p2], [w0, w1, w2]))
    };
    let on = |axis: ParamAxis, hi: bool| {
        let (pts, w) = row(axis, hi)?;
        let kv = surface.knot_vector(other(axis));
        let sides = surface.knot_vector(axis).domain();
        let f = if hi { sides.max() } else { sides.min() };
        arc_pcurve(circle, (&pts, &w), kv, (axis, f), over, tol)
    };
    for &axis in &axes {
        match (on(axis, false), on(axis, true)) {
            // A seam, as in `nurbs_iso`.
            (Some(pc), Some(_)) if surface.period(axis).is_some() => return Some(pc),
            (Some(_), Some(_)) => return None,
            (Some(pc), None) | (None, Some(pc)) => return Some(pc),
            (None, None) => {}
        }
    }
    // Only a side of the domain, where the iso is a row of the net: an inner iso would
    // need the inversion of a point, which every circle on every other quadratic net would
    // pay to be refused; [`pcurve_through`] takes one from a caller who has it.
    None
}

/// Whether the iso curves at a fixed parameter along `axis` are one rational quadratic span
/// each, of three control points.
fn one_arc(surface: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    let kv = surface.knot_vector(other(axis));
    kv.degree() == 2 && kv.point_count() == 3
}

/// [`conic_iso`] for the iso curve of the control row `(points, weights)` on the knots
/// `kv`, at `f` along `axis`.
fn arc_pcurve(
    circle: &Circle,
    (pts, w): (&[[f64; 3]; 3], &[f64; 3]),
    kv: &KnotVector,
    (axis, f): (ParamAxis, f64),
    over: Extent1d,
    tol: f64,
) -> Option<Curve2> {
    let [p0, _, p2] = *pts;
    let [w0, _, w2] = *w;
    let (s0, s1) = (kv.knots().first().copied()?, kv.knots().last().copied()?);
    if s0 >= s1 || kv.knots().len() != 6 || kv.degree() != 2 || (w2 / w0 - 1.0).abs() > 1e-9 {
        return None;
    }
    let (o, fx, sy) = (
        circle.frame().origin(),
        *circle.frame().x(),
        *circle.frame().y() * circle.sense().sign(),
    );
    // The arc's ends stand on the circle: the cheap refusal for the rest.
    let radius = circle.radius().mm();
    let off = |p: [f64; 3]| {
        let d = Point3::new(p[0], p[1], p[2]) - o;
        ((d.length() - radius).abs()).max(d.dot(*circle.frame().z()).abs())
    };
    if !(off(p0) <= tol && off(p2) <= tol) {
        return None;
    }
    let at = |p: [f64; 3]| {
        let d = Point3::new(p[0], p[1], p[2]) - o;
        fmath::atan2(d.dot(sy), d.dot(fx))
    };
    let (t0, t2) = (at(p0), at(p2));
    // The signed angle swept from the first end to the last, `(-pi, pi]`.
    let sweep = fmath::atan2(fmath::sin(t2 - t0), fmath::cos(t2 - t0));
    let extent = sweep.abs();
    if !(1e-6..PI - 1e-3).contains(&extent) {
        return None;
    }
    let mid = t0 + 0.5 * sweep;
    let half = fmath::cos(0.5 * extent);
    let r = circle.radius().mm();
    let on_circle = |t: f64, k: f64| -> [f64; 3] {
        let p = o + (fx * fmath::cos(t) + sy * fmath::sin(t)) * (r * k);
        [p.x, p.y, p.z]
    };
    // The circle's own standard-form arc over the iso's parameters, at the iso's weights.
    let iso = NurbsCurve::new(kv.clone(), pts.to_vec(), Some(w.to_vec())).ok()?;
    let reference = NurbsCurve::new(
        kv.clone(),
        vec![
            on_circle(t0, 1.0),
            on_circle(mid, 1.0 / half),
            on_circle(t2, 1.0),
        ],
        Some(vec![w0, w0 * half, w0]),
    )
    .ok()?;
    if scx_nurbs::deviation::distance(&iso, &reference).ok()? > tol {
        return None;
    }
    // The angle's start: whole turns so the interval's middle is nearest the arc's.
    let at_mid = 0.5 * (over.min() + over.max());
    let mid = mid + TAU * ((at_mid - mid) / TAU).round();
    let slack = 1e-9;
    let half_extent = 0.5 * extent + slack;
    if (over.min() - mid).abs() > half_extent || (over.max() - mid).abs() > half_extent {
        return None;
    }
    // The quarter arc's span the same rate would give ([`Arcs::mobius`]).
    let span = (s1 - s0) * fmath::tan(0.125 * PI) / fmath::tan(0.25 * extent);
    let arcs = Arcs::mobius(span).ok()?;
    // `psi = t - mid` running along the iso, or `mid - t` against it.
    let (start, sense) = if sweep > 0.0 {
        (-mid, Sense::Forward)
    } else {
        (mid, Sense::Reversed)
    };
    let along = match axis {
        ParamAxis::U => AngleAxis::V,
        ParamAxis::V => AngleAxis::U,
    };
    AngleLine2::on_arc(arcs, 0.5 * (s0 + s1), along, start, sense, f)
        .ok()
        .map(Curve2::AngleLine)
}

/// The other parameter direction.
const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

/// The work [`nurbs_iso`] may spend on finding an inner iso's parameter.
const ISO_BUDGET: u64 = 1_000_000;

/// [`nurbs_iso`] for the curve as it runs or reversed ([`NurbsCurve::reversed`], on the
/// negated parameter: an edge run against the row, a closed form turned to run along
/// `n_a x n_b`), the reversed curve's line run backwards.
fn iso_line(
    curve: &NurbsCurve<3>,
    surface: &NurbsSurface<3>,
    start: Point3,
    over: Extent1d,
    tol: f64,
) -> Option<Curve2> {
    if let Some(pc) = nurbs_iso(curve, surface, start, over, tol) {
        return Some(pc);
    }
    let back = Extent1d::new(-over.max(), -over.min())?;
    let held = [ParamAxis::U, ParamAxis::V].iter().any(|&a| {
        let d = surface.knot_vector(a).domain();
        d.min() <= back.min() && back.max() <= d.max()
    });
    if !held {
        return None;
    }
    match nurbs_iso(&curve.reversed(), surface, start, back, tol)? {
        Curve2::Line(l) => {
            let v = l.direction();
            Line2::new(l.origin(), Vec2::new(-v.x, -v.y))
                .ok()
                .map(Curve2::Line)
        }
        _ => None,
    }
}

/// The distance from `p` to the surface, in closed form; `None` for a NURBS surface.
fn distance(surface: &Surface, p: Point3) -> Option<f64> {
    let local = |a: Axes| {
        let d = p - a.o;
        let (x, y, h) = (d.dot(a.x), d.dot(a.y), d.dot(a.z));
        (fmath::hypot(x, y), h)
    };
    Some(match surface {
        Surface::Plane(s) => (p - s.frame().origin()).dot(*s.frame().z()).abs(),
        Surface::Cylinder(s) => {
            let (rho, _) = local(Axes::new(s.frame(), s.sense()));
            (rho - s.radius().mm()).abs()
        }
        Surface::Cone(s) => {
            let (rho, h) = local(Axes::new(s.frame(), s.sense()));
            cone_distance(s, rho, h)
        }
        Surface::Sphere(s) => ((p - s.frame().origin()).length() - s.radius().mm()).abs(),
        Surface::Torus(s) => {
            let (rho, h) = local(Axes::new(s.frame(), s.sense()));
            (fmath::hypot(rho - s.major().mm(), h) - s.minor().mm()).abs()
        }
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    })
}

/// The distance from the point at radius `rho` and height `h` to the cone's nappe: in the
/// half-plane of `(rho, h)`, the nappe is the ray from the apex through `(r, 0)`.
fn cone_distance(c: &Cone, rho: f64, h: f64) -> f64 {
    let (r, k) = (c.radius().mm(), c.slope());
    let apex_h = -r / k;
    let (dr, dh) = (rho, h - apex_h);
    // The ray's direction, from the apex toward `(r, 0)`: `(k, 1)` when the apex is below
    // (`k > 0`), `(-k, -1)` when above.
    let n = fmath::hypot(k, 1.0);
    let (gr, gh) = (k.abs() / n, k.signum() / n);
    let along = dr * gr + dh * gh;
    if along > 0.0 {
        (dr * gh - dh * gr).abs()
    } else {
        fmath::hypot(dr, dh)
    }
}

/// The closed form for the pair, from the curve's sample points; `Ok(None)` where the pair
/// has none here.
fn closed_form(
    curve: &Curve,
    surface: &Surface,
    points: &[Point3; SAMPLES],
    over: Extent1d,
) -> Result<Option<Curve2>, PcurveError> {
    // Every angle direction here is a turn whose period is the domain's (the cylinder's
    // `2 pi r`, the others' 1) or the sphere's half turn (63 D13).
    let turn = |d: ParamDomain| d.period().map(Arcs::turn);
    Ok(match surface {
        Surface::Plane(s) => on_plane(curve, s),
        Surface::Cylinder(s) => {
            let axes = Axes::new(s.frame(), s.sense());
            let from_step = |phi: f64| s.from_step(Point2::new(phi, 0.0)).x;
            let u = s.domain().u;
            match curve {
                Curve::Circle(c) => {
                    turn(u).and_then(|a| parallel(c, &axes, over, a, u, |h, _| h, NEAR))
                }
                Curve::Ellipse(e) => {
                    turn(u).and_then(|a| section(e, &axes, s.radius().mm(), over, a, u))
                }
                _ => ruling(curve, &axes, points, from_step, u),
            }
        }
        Surface::Cone(s) => {
            let axes = Axes::new(s.frame(), s.sense());
            let from_step = |phi: f64| s.from_step(Point2::new(phi, 0.0)).x;
            let u = s.domain().u;
            match curve {
                Curve::Circle(c) => {
                    turn(u).and_then(|a| parallel(c, &axes, over, a, u, |h, _| h, NEAR))
                }
                _ => ruling(curve, &axes, points, from_step, u),
            }
        }
        Surface::Sphere(s) => {
            let (Curve::Circle(c), Some(ua)) = (curve, turn(s.domain().u)) else {
                return Ok(None);
            };
            let axes = Axes::new(s.frame(), s.sense());
            let u = s.domain().u;
            let lat = |h: f64, rho: f64| s.from_step(Point2::new(0.0, fmath::atan2(h, rho))).y;
            match parallel(c, &axes, over, ua, u, lat, NEAR) {
                Some(pc) => Some(pc),
                None => sphere_meridian(c, &axes, over, (ua, u), NEAR, POLE_SLACK)?,
            }
        }
        Surface::Torus(s) => {
            let (u, v) = (s.domain().u, s.domain().v);
            let (Curve::Circle(c), Some(ua), Some(va)) = (curve, turn(u), turn(v)) else {
                return Ok(None);
            };
            let axes = Axes::new(s.frame(), s.sense());
            let major = s.major().mm();
            let tube = |h: f64, rho: f64| {
                in_window(
                    s.from_step(Point2::new(0.0, fmath::atan2(h, rho - major)))
                        .y,
                    v,
                )
            };
            parallel(c, &axes, over, ua, u, tube, NEAR)
                .or_else(|| tube_circle(c, &axes, major, over, (ua, u), (va, v), NEAR))
        }
        Surface::Nurbs(_) | Surface::Procedural(_) => None,
    })
}

/// The curve through the surface's chart ([`OnChart`]), for a curve on an analytic surface
/// with no other closed form: `Ok(None)` for a NURBS surface, and where the curve's angle
/// spans a band half a period wide or more about the straight line between its ends' (the
/// branch rule `OnChart` lifts by, nearest to the band's centre line, would be unsafe there);
/// [`PcurveError::CrossesPole`] where the curve meets the axis (a pole, an apex) inside the
/// interval; [`PcurveError::NoClosedForm`] (as `None`) where it meets it at an end, where
/// the angle has no value.
///
/// The angle is unwrapped across `DENSE` samples, each step halved until it turns less than
/// an eighth of the period; the axis is found from the samples' distances to it, each local
/// least one near enough to reach the axis refined by golden section.
fn on_chart(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    tol: f64,
) -> Result<Option<Curve2>, PcurveError> {
    let Some(chart) = surface.chart() else {
        return Ok(None);
    };
    let axes = Axes::new(chart.frame(), chart.sense());
    let off_axis = |t: f64| {
        let (x, y, _) = axes.local(curve.point(t));
        fmath::hypot(x, y)
    };
    let (lo, hi) = (over.min(), over.max());
    let ts: [f64; DENSE] = core::array::from_fn(|i| match i {
        0 => lo,
        i if i == DENSE - 1 => hi,
        i => lo + (hi - lo) * (i as f64 / (DENSE - 1) as f64),
    });
    let points = ts.map(|t| curve.point(t));
    let axis = !matches!(surface, Surface::Plane(_) | Surface::Cylinder(_));
    if axis {
        if off_axis(lo) <= tol || off_axis(hi) <= tol {
            return Ok(None);
        }
        if let Some(at) = axis_crossing(&ts, &points, &axes, off_axis, tol) {
            return Err(PcurveError::CrossesPole { at });
        }
    }
    let periods = chart.periods();
    let windows = [surface.domain().u, surface.domain().v];
    let first = chart.inverse(points[0]);
    let mut start = [first.x, first.y];
    for ((s, w), p) in start.iter_mut().zip(windows).zip(periods) {
        if p.is_some() {
            *s = in_window(*s, w);
        }
    }
    // Every coordinate (unwrapped where periodic) at each parameter the walk visits.
    let mut walk: Vec<(f64, [f64; 2])> = vec![(lo, start)];
    for (&t, &p) in ts.iter().zip(&points).skip(1) {
        let (t0, at0) = walk.last().copied().unwrap_or((lo, start));
        step(&chart, curve, periods, (t0, at0), (t, p), 0, &mut walk);
    }
    let end = walk.last().map_or(start, |w| w.1);
    // The reference line: the chord between the lifted ends, moved to the middle of the
    // band the curve's lifted values span about it. The nearest lift is the curve's own
    // while the band's half-width is under half a period; a quarter keeps a margin.
    let mut reference = [start, end];
    for (k, p) in periods.iter().enumerate() {
        let Some(p) = *p else { continue };
        let (a, b) = (coord(start, k), coord(end, k));
        let (low, high) = walk
            .iter()
            .fold((0.0_f64, 0.0_f64), |(low, high), &(t, at)| {
                let d = coord(at, k) - (a + (b - a) * ((t - lo) / (hi - lo)));
                (low.min(d), high.max(d))
            });
        if high - low >= 0.5 * p {
            return Ok(None);
        }
        let mid = 0.5 * (low + high);
        for r in &mut reference {
            if let Some(c) = r.get_mut(k) {
                *c += mid;
            }
        }
    }
    let [r0, r1] = reference.map(|r| Point2::new(r[0], r[1]));
    let Ok(pc) = OnChart::new(curve.clone(), chart, over, [r0, r1]) else {
        return Ok(None);
    };
    match certify(curve, &pc, &axes, over, tol, axis, periods)? {
        Verdict::Clear => Ok(Some(Curve2::from(pc))),
        Verdict::Band => Ok(None),
    }
}

pub(crate) fn coord(at: [f64; 2], k: usize) -> f64 {
    at.get(k).copied().unwrap_or(f64::NAN)
}

/// Walk from `(t0, at0)` to the parameter `t1` (its point `p1`): push `t1`'s coordinates,
/// each periodic one the period's copy nearest the previous, halving the step (to a depth of
/// `MAX_HALVINGS`) while a periodic one turns by an eighth of its period or more.
pub(crate) fn step(
    chart: &Chart,
    curve: &Curve,
    periods: [Option<f64>; 2],
    (t0, at0): (f64, [f64; 2]),
    (t1, p1): (f64, Point3),
    depth: usize,
    walk: &mut Vec<(f64, [f64; 2])>,
) {
    let raw = chart.inverse(p1);
    let mut at1 = [raw.x, raw.y];
    let mut fast = false;
    for ((a1, &a0), p) in at1.iter_mut().zip(&at0).zip(periods) {
        let Some(p) = p else { continue };
        let d = *a1 - a0;
        let d = d - p * (d / p).round();
        *a1 = a0 + d;
        fast |= d.abs() >= 0.125 * p;
    }
    let mid = 0.5 * (t0 + t1);
    if fast && depth < MAX_HALVINGS && t0 < mid && mid < t1 {
        step(
            chart,
            curve,
            periods,
            (t0, at0),
            (mid, curve.point(mid)),
            depth + 1,
            walk,
        );
        let m = walk.last().copied().unwrap_or((t0, at0));
        step(chart, curve, periods, m, (t1, p1), depth + 1, walk);
        return;
    }
    walk.push((t1, at1));
}

/// The parameter inside the interval where the curve meets the surface's axis, within
/// `tol`: each sample nearer the axis than both its neighbours and than the chord between
/// them (so the curve might reach the axis between them) is refined by golden section.
pub(crate) fn axis_crossing(
    ts: &[f64; DENSE],
    points: &[Point3; DENSE],
    axes: &Axes,
    off_axis: impl Fn(f64) -> f64,
    tol: f64,
) -> Option<f64> {
    let rho = points.map(|p| {
        let (x, y, _) = axes.local(p);
        fmath::hypot(x, y)
    });
    for i in 1..DENSE - 1 {
        let (Some(&[r0, r1, r2]), Some(&[t0, _, t2]), Some(&[p0, _, p2])) = (
            rho.get(i - 1..=i + 1)
                .and_then(|s| <&[f64; 3]>::try_from(s).ok()),
            ts.get(i - 1..=i + 1)
                .and_then(|s| <&[f64; 3]>::try_from(s).ok()),
            points
                .get(i - 1..=i + 1)
                .and_then(|s| <&[Point3; 3]>::try_from(s).ok()),
        ) else {
            continue;
        };
        if r1 > r0 || r1 > r2 || r1 > (p2 - p0).length() {
            continue;
        }
        let (at, r) = golden_min(&off_axis, t0, t2);
        if r <= tol {
            return Some(at);
        }
    }
    None
}

/// The least of `f` over `[a, b]` by golden section, `(t, f(t))`, for `f` with one local
/// least there.
pub(crate) fn golden_min(f: &impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> (f64, f64) {
    const G: f64 = 0.618_033_988_749_894_8;
    let mut c = b - G * (b - a);
    let mut d = a + G * (b - a);
    let (mut fc, mut fd) = (f(c), f(d));
    for _ in 0..GOLDEN_STEPS {
        if !(a < c && c < d && d < b) {
            break;
        }
        if fc <= fd {
            (b, d, fd) = (d, c, fc);
            c = b - G * (b - a);
            fc = f(c);
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + G * (b - a);
            fd = f(d);
        }
    }
    if fc <= fd { (c, fc) } else { (d, fd) }
}

/// The circle's angle in the plane of the orthonormal `e1` and `e2`: `(alpha, s)` with the
/// circle's radial direction at `t` equal to `cos(alpha + s t) e1 + sin(alpha + s t) e2`
/// (for a circle in that plane), `s` [`Sense::Forward`] for `+1`.
///
/// The circle runs `cos t Fx + sigma sin t Fy` with `Fy = Fz x Fx`; with `Fz = ±(e1 x e2)`,
/// `Fy` is `Fx` turned a quarter forward or back in the plane, so `s` is the sign of
/// `sigma (Fz . (e1 x e2))`.
fn in_plane(c: &Circle, e1: Vec3, e2: Vec3) -> (f64, Sense) {
    let fx = *c.frame().x();
    let alpha = fmath::atan2(fx.dot(e2), fx.dot(e1));
    let with = c.frame().z().dot(e1.cross(e2)) >= 0.0;
    let s = match (with, c.sense()) {
        (true, Sense::Forward) | (false, Sense::Reversed) => Sense::Forward,
        _ => Sense::Reversed,
    };
    (alpha, s)
}

/// `start` moved by whole turns so the coordinate `arcs.parameter(start + s t0)` at the
/// interval's start lies in the window (07 §3 rule 5); unchanged for a direction that is
/// not periodic.
fn place(start: f64, s: Sense, t0: f64, arcs: Arcs, window: ParamDomain) -> f64 {
    let ParamDomain::Periodic { period, base, .. } = window else {
        return start;
    };
    let at = |a: f64| arcs.parameter(a + s.sign() * t0);
    let u0 = at(start);
    let a = start + ((in_window(u0, window) - u0) / period).round() * TAU;
    // How far the coordinate at `t0` is outside the half-open window (the top itself a
    // least step outside). At the seam the rounded parameter can be just outside on either
    // side; the turn nearest the window is kept.
    let outside = |a: f64| {
        let u = at(a);
        if (base..base + period).contains(&u) {
            0.0
        } else {
            (base - u).max(u - (base + period)).max(f64::MIN_POSITIVE)
        }
    };
    [a, a + TAU, a - TAU]
        .into_iter()
        .min_by(|x, y| outside(*x).total_cmp(&outside(*y)))
        .unwrap_or(a)
}

/// A circle about the axis (a parallel): `u` the arc parameter of the azimuth, `v` fixed at
/// `v_of(h, rho)` for the circle's height `h` along the axis and its radius `rho`. `None`
/// when the circle's axis or centre is not within `near` of the surface's axis (`NEAR`, or
/// a reach as [`near_form`] gives it).
fn parallel(
    c: &Circle,
    axes: &Axes,
    over: Extent1d,
    arcs: Arcs,
    window: ParamDomain,
    v_of: impl Fn(f64, f64) -> f64,
    near: f64,
) -> Option<Curve2> {
    let rho = c.radius().mm();
    let d = c.frame().origin() - axes.o;
    let h = d.dot(axes.z);
    let off_axis = (d - axes.z * h).length();
    if c.frame().z().cross(axes.z).length() > near || off_axis > near * rho {
        return None;
    }
    let (alpha, s) = in_plane(c, axes.x, axes.y);
    let start = place(alpha, s, over.min(), arcs, window);
    let line = AngleLine2::new(arcs, AngleAxis::U, start, s, v_of(h, rho), 0.0).ok()?;
    Some(Curve2::AngleLine(line))
}

/// A plane's oblique section of a cylinder (an ellipse whose centre is on the axis): `u` the
/// arc parameter of the azimuth `alpha + s t`, `v = h + p cos t + q sin t` (63 §4.14).
/// `None` when the centre is not within `NEAR` of the axis.
///
/// The ellipse runs `O + a cos t X + sigma b sin t Y`. Along the axis it projects onto the
/// cylinder's circle, so `A = a X_h` and `B = sigma b Y_h` (the parts across the axis) are
/// conjugate semi-diameters of a circle of radius `r`: perpendicular and of length `r`.
/// Then the projection is `r (cos(alpha + s t), sin(alpha + s t))` with `alpha` the azimuth
/// of `A` and `s` the turn from `A` to `B`, and the height is `(O - o).z + (A_z) cos t +
/// (B_z) sin t` for the axial parts. Both hold for every `t`, so the pcurve keeps the
/// ellipse's parameter; the lifting check catches an ellipse near this but not in it.
fn section(
    e: &Ellipse,
    axes: &Axes,
    r: f64,
    over: Extent1d,
    arcs: Arcs,
    window: ParamDomain,
) -> Option<Curve2> {
    let d = e.frame().origin() - axes.o;
    let h = d.dot(axes.z);
    if (d - axes.z * h).length() > NEAR * r {
        return None;
    }
    let a = *e.frame().x() * e.semi_x().mm();
    let b = *e.frame().y() * (e.semi_y().mm() * e.sense().sign());
    let (ax, ay) = (a.dot(axes.x), a.dot(axes.y));
    let (bx, by) = (b.dot(axes.x), b.dot(axes.y));
    let alpha = fmath::atan2(ay, ax);
    let s = if ax * by - ay * bx >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let start = place(alpha, s, over.min(), arcs, window);
    let wave = AngleWave2::new(arcs, start, s, h, a.dot(axes.z), b.dot(axes.z)).ok()?;
    Some(Curve2::AngleWave(wave))
}

/// `u` of the azimuth of the horizontal unit vector `d`, in the window.
fn azimuth(axes: &Axes, d: Vec3, arcs: Arcs, window: ParamDomain) -> f64 {
    in_window(
        arcs.parameter(fmath::atan2(d.dot(axes.y), d.dot(axes.x))),
        window,
    )
}

/// One half-plane of a sphere's meridian: the horizontal direction `d` of the half-plane,
/// the latitude `start + s t`, the latitude at the interval's start (in `(-pi, pi]`), and
/// whether the interval stays in `[-pi/2, pi/2]`.
struct Half {
    d: Vec3,
    start: f64,
    s: Sense,
    lat0: f64,
    fits: bool,
}

/// A sphere's great circle through the poles (a meridian): `v` the latitude's arc
/// parameter, `u` fixed at the azimuth of the half of the circle the interval runs on.
/// `Ok(None)` when the circle is not within `near` of a meridian;
/// [`PcurveError::CrossesPole`] when the interval passes a pole by more than `slack`
/// (radians of latitude), or by more than the circle's own [`pole_rounding`] where that is
/// larger. A half that passes a pole by more than `POLE_SLACK` but at most that (a sphere
/// fitted with its pole a little off the meridian's end, or a far circle whose end
/// parameters carry its points' rounding) has its latitude moved back by that much, to end
/// on the pole: it is then not the circle's pcurve but one within `slack` times the radius
/// of it. Under `slack` = `POLE_SLACK` that is the rounding of the circle's points, so the
/// curve's own pcurve is moved only by what its ends could not resolve. An interval that
/// passes both poles is longer than a half: refused, unless it is a half within the
/// rounding (both excesses together within [`pole_rounding`]), which is then centred so
/// each end passes its pole by half the excess.
fn sphere_meridian(
    c: &Circle,
    axes: &Axes,
    over: Extent1d,
    (ua, u): (Arcs, ParamDomain),
    near: f64,
    slack: f64,
) -> Result<Option<Curve2>, PcurveError> {
    let rho = c.radius().mm();
    let fz = *c.frame().z();
    let off_centre = (c.frame().origin() - axes.o).length();
    if fz.dot(axes.z).abs() > near || off_centre > near * rho {
        return Ok(None);
    }
    let Some(d) = axes.z.cross(fz).normalized() else {
        return Ok(None);
    };
    let (t0, t1) = (over.min(), over.max());
    let rounding = pole_rounding(c);
    let slack = slack.max(rounding);
    let half = |d: Vec3| {
        let (alpha, s) = in_plane(c, d, axes.z);
        let sign = s.sign();
        // The latitude at `t0`, reduced by whole turns into `(-pi, pi]`.
        let raw = alpha + sign * t0;
        let lat0 = raw - TAU * ((raw - PI) / TAU).ceil();
        let start = lat0 - sign * t0;
        let lat1 = start + sign * t1;
        let fits = lat0.min(lat1) >= -FRAC_PI_2 - slack && lat0.max(lat1) <= FRAC_PI_2 + slack;
        Half {
            d,
            start,
            s,
            lat0,
            fits,
        }
    };
    let halves = [half(*d), half(-*d)];
    if let Some(h) = halves.iter().find(|h| h.fits) {
        let other = azimuth(axes, h.d, ua, u);
        // Past a pole by more than `POLE_SLACK` (only under a `slack` beyond it): moved
        // back onto it. Past both is longer than a half and refused.
        let lat1 = h.start + h.s.sign() * t1;
        let (lo, hi) = (h.lat0.min(lat1), h.lat0.max(lat1));
        let (under, over) = (-FRAC_PI_2 - lo, hi - FRAC_PI_2);
        let start = match (under > POLE_SLACK, over > POLE_SLACK) {
            (false, false) => h.start,
            (true, false) => h.start + under,
            (false, true) => h.start - over,
            (true, true) if under + over <= rounding => h.start + 0.5 * (under - over),
            (true, true) => {
                return Err(PcurveError::CrossesPole {
                    at: (FRAC_PI_2 * h.s.sign() - h.start) * h.s.sign(),
                });
            }
        };
        let line = AngleLine2::new(Arcs::half(), AngleAxis::V, start, h.s, other, 0.0);
        return Ok(line.ok().map(Curve2::AngleLine));
    }
    // The interval starts on one half and leaves it through the pole it moves toward.
    let h = halves
        .iter()
        .find(|h| h.lat0.abs() <= FRAC_PI_2 + rounding)
        .unwrap_or(&halves[0]);
    let sign = h.s.sign();
    Err(PcurveError::CrossesPole {
        at: (FRAC_PI_2 * sign - h.start) * sign,
    })
}

/// A torus's tube circle (a meridian): `v` the tube angle's arc parameter, `u` fixed at the
/// azimuth of the tube's centre. `None` when the circle is not within `near` of one.
fn tube_circle(
    c: &Circle,
    axes: &Axes,
    major: f64,
    over: Extent1d,
    (ua, u): (Arcs, ParamDomain),
    (va, v): (Arcs, ParamDomain),
    near: f64,
) -> Option<Curve2> {
    let rho = c.radius().mm();
    let to_centre = c.frame().origin() - axes.o;
    let h = to_centre.dot(axes.z);
    let (dist, d) = (to_centre - axes.z * h).length_and_unit()?;
    let d = *d;
    let fz = *c.frame().z();
    let fits = h.abs() <= near * rho
        && (dist - major).abs() <= near * major
        && fz.dot(d).abs() <= near
        && fz.dot(axes.z).abs() <= near;
    if !fits {
        return None;
    }
    let (alpha, s) = in_plane(c, d, axes.z);
    let start = place(alpha, s, over.min(), va, v);
    let line = AngleLine2::new(va, AngleAxis::V, start, s, azimuth(axes, d, ua, u), 0.0).ok()?;
    Some(Curve2::AngleLine(line))
}

/// A curve on a plane through the plane's affine uv, `((p - O) . X, (p - O) . Y)`: exact
/// for every kind, the frame orthonormal.
fn on_plane(curve: &Curve, plane: &Plane) -> Option<Curve2> {
    let f = plane.frame();
    let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
    let at = |p: Point3| {
        let d = p - o;
        Point2::new(d.dot(x), d.dot(y))
    };
    let along = |v: Vec3| Vec2::new(v.dot(x), v.dot(y));
    Some(match curve {
        Curve::Line(l) => Curve2::Line(Line2::new(at(l.origin()), along(l.direction())).ok()?),
        Curve::Circle(c) => {
            let (frame, sense) = conic_frame(c.frame(), c.sense(), at, along, z)?;
            Curve2::Circle(Circle2::new(frame, c.radius(), sense).ok()?)
        }
        Curve::Ellipse(e) => {
            let (frame, sense) = conic_frame(e.frame(), e.sense(), at, along, z)?;
            Curve2::Ellipse(Ellipse2::new(frame, e.semi_x(), e.semi_y(), sense).ok()?)
        }
        Curve::Parabola(c) => {
            let (frame, sense) = conic_frame(c.frame(), c.sense(), at, along, z)?;
            Curve2::Parabola(Parabola2::new(frame, c.focal(), sense).ok()?)
        }
        Curve::Hyperbola(h) => {
            let (frame, sense) = conic_frame(h.frame(), h.sense(), at, along, z)?;
            Curve2::Hyperbola(Hyperbola2::new(frame, h.semi_x(), h.semi_y(), sense).ok()?)
        }
        Curve::Nurbs(n) => {
            let points = n.points().iter().map(|p| {
                let q = at(Point3::new(p[0], p[1], p[2]));
                [q.x, q.y]
            });
            let weights = n.weights().map(<[f64]>::to_vec);
            let n2 = NurbsCurve::new(n.knot_vector().clone(), points.collect(), weights).ok()?;
            Curve2::Nurbs(Arc::new(n2))
        }
        _ => return None,
    })
}

/// A conic's frame in the plane's uv: its centre and x axis mapped, run the other way when
/// its z is against the plane's.
fn conic_frame(
    frame: &scx_num::frame::Frame,
    sense: Sense,
    at: impl Fn(Point3) -> Point2,
    along: impl Fn(Vec3) -> Vec2,
    z: Vec3,
) -> Option<(Frame2, Sense)> {
    let frame2 = Frame2::new(at(frame.origin()), along(*frame.x()))?;
    let flip = frame.z().dot(z) < 0.0;
    Some((frame2, if flip { sense.reversed() } else { sense }))
}

/// A line along a ruling of a cylinder or cone: `u` fixed where the line is, `v` its height
/// along the effective axis, `v0 + t (D . Z)`. `from_step` maps an angle to `u`.
fn ruling(
    curve: &Curve,
    axes: &Axes,
    points: &[Point3; SAMPLES],
    from_step: impl Fn(f64) -> f64,
    window: ParamDomain,
) -> Option<Curve2> {
    let Curve::Line(l) = curve else {
        return None;
    };
    // The azimuth from the sample farthest from the axis (a cone's ruling may reach the apex).
    let radial = |p: Point3| {
        let d = p - axes.o;
        (d.dot(axes.x), d.dot(axes.y))
    };
    let (x, y) = points
        .iter()
        .map(|&p| radial(p))
        .max_by(|a, b| fmath::hypot(a.0, a.1).total_cmp(&fmath::hypot(b.0, b.1)))?;
    let u = in_window(from_step(fmath::atan2(y, x)), window);
    let rate = l.direction().dot(axes.z);
    let v0 = (l.origin() - axes.o).dot(axes.z);
    Line2::new(Point2::new(u, v0), Vec2::new(0.0, rate))
        .ok()
        .map(Curve2::Line)
}

/// `u` moved by whole periods into the window `[base, base + period)` of a periodic
/// direction; unchanged otherwise.
pub(crate) fn in_window(u: f64, window: ParamDomain) -> f64 {
    let ParamDomain::Periodic { period, base, .. } = window else {
        return u;
    };
    let k = ((u - base) / period).floor();
    let mut w = u - k * period;
    if w >= base + period {
        w -= period;
    }
    if w < base {
        w += period;
    }
    w
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cylinder, Sphere, Torus};
    use core::f64::consts::FRAC_PI_2;
    use scx_curve::{Circle, Ellipse, Hyperbola, Line, Parabola};
    use scx_num::frame::Frame;
    use scx_num::hash::Rng;
    use scx_num::math::PI;
    use scx_num::units::Length;
    use scx_nurbs::Approach;
    use scx_nurbs::KnotVector;
    use scx_testkit::sample;

    fn frame(rng: &mut Rng, scale: f64) -> Frame {
        let f = sample::frame(rng, scale);
        Frame::new(Point3::from(f.origin), Vec3::from(f.z), Vec3::from(f.x)).unwrap()
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The resolution whose approximation tolerance is `approx`, which `pcurve_of` reads
    /// (twice it is exact).
    fn res(approx: f64) -> Resolution {
        Resolution::new(mm(approx * 2.0)).unwrap()
    }

    fn span(lo: f64, hi: f64) -> Extent1d {
        Extent1d::new(lo, hi).unwrap()
    }

    const TOL: f64 = 1e-9;

    /// The truth check: a fine sampling of `over` mapped through the pcurve and then the
    /// surface lands back on the curve at the same parameter, to rounding of the sizes.
    fn lifts(curve: &Curve, surface: &Surface, pc: &Curve2, over: Extent1d, size: f64) {
        for i in 0..=100 {
            let t = over.min() + (over.max() - over.min()) * (f64::from(i) / 100.0);
            let got = surface.point(pc.point(t));
            let want = curve.point(t);
            let miss = (got - want).length();
            assert!(
                miss <= 1e-12 * size,
                "{curve:?} on {surface:?} at {t}: {miss}"
            );
        }
    }

    fn exact(curve: &Curve, surface: &Surface, over: Extent1d, size: f64) -> Curve2 {
        let pc = pcurve_of(curve, surface, over, res(TOL * size))
            .unwrap_or_else(|e| panic!("{curve:?} on {surface:?}: {e}"));
        lifts(curve, surface, &pc, over, size);
        pc
    }

    /// A circle on the iso curve of a NURBS patch that is one conic arc of a non-quarter
    /// extent gets the exact angle line (`PF500`), whichever way the arc and the circle run
    /// and wherever the parameter starts, and it lifts onto the circle to rounding.
    #[test]
    fn a_circle_on_a_conic_iso_is_an_exact_angle_line() {
        use scx_nurbs_surface::Net;
        let (r, z) = (10.0, 5.0);
        for (t0, extent, rev_arc) in [
            (0.4_f64, 1.9_f64, false),
            (0.4, 1.9, true),
            (-1.0, 0.7, false),
        ] {
            for rev_circle in [false, true] {
                let half = fmath::cos(0.5 * extent);
                let tm = t0 + 0.5 * extent;
                let arc = |k: f64, h: f64| {
                    let at = |t: f64, m: f64| [k * m * fmath::cos(t), k * m * fmath::sin(t), h];
                    let mut row = [at(t0, 1.0), at(tm, 1.0 / half), at(t0 + extent, 1.0)];
                    if rev_arc {
                        row.reverse();
                    }
                    row
                };
                let (a, b) = (arc(r, 0.0), arc(0.7 * r, z));
                let pts: Vec<[f64; 3]> = a.into_iter().chain(b).collect();
                let w = vec![1.0, half, 1.0, 1.0, half, 1.0];
                let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let kv = KnotVector::new(2, vec![3.0, 3.0, 3.0, 5.0, 5.0, 5.0]).unwrap();
                let net = Net::new(2, 3, pts).unwrap();
                let wn = Net::new(2, 3, w).unwrap();
                let surface =
                    Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, Some(wn)).unwrap()));
                let mut circle = Circle::new(Frame::WORLD, mm(r), Sense::Forward).unwrap();
                // The circle's angle `t` is the arc's own, or its negation reversed.
                let (lo, hi) = (t0 + 0.05, t0 + extent - 0.1);
                let over = if rev_circle {
                    circle = circle.reversed();
                    span(-hi, -lo)
                } else {
                    span(lo, hi)
                };
                let curve = Curve::Circle(circle);
                let pc = exact(&curve, &surface, over, r);
                assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
                // The whole arc, to its ends.
                let whole = if rev_circle {
                    span(-(t0 + extent), -t0)
                } else {
                    span(t0, t0 + extent)
                };
                let pc = exact(&curve, &surface, whole, r);
                assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
                // Past the arc's ends there is no form here: the interval is refused or fitted.
                let past = if rev_circle {
                    span(-(t0 + extent) - 0.3, -t0)
                } else {
                    span(t0, t0 + extent + 0.3)
                };
                let e = pcurve_of(&curve, &surface, past, res(TOL * r));
                assert!(!matches!(e, Ok(Curve2::AngleLine(_))), "{e:?}");
            }
        }
    }

    /// A curve off the surface is reported at its farthest sample, not its first one past
    /// the tolerance (FU1): a line leaving a plane at its end, a tilted circle at its middle.
    #[test]
    fn not_on_surface_reports_the_largest_miss() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 1e-3)).unwrap();
        let got = pcurve_of(&Curve::Line(line), &plane, span(0.0, 1.0), res(1e-4));
        let Err(PcurveError::NotOnSurface { at, miss }) = got else {
            panic!("{got:?}")
        };
        assert_eq!(at, 1.0);
        let end = line.point(1.0).z;
        assert!((miss - end).abs() <= 1e-15, "{miss} against {end}");
        let tilted = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -0.01, 1.0), Vec3::X).unwrap();
        let c = Circle::new(tilted, mm(2.0), Sense::Forward).unwrap();
        let got = pcurve_of(&Curve::Circle(c), &plane, span(0.0, PI), res(1e-3));
        let Err(PcurveError::NotOnSurface { at, miss }) = got else {
            panic!("{got:?}")
        };
        assert!((at - FRAC_PI_2).abs() <= 1e-15, "{at}");
        let top = c.point(FRAC_PI_2).z.abs();
        assert!((miss - top).abs() <= 1e-15, "{miss} against {top}");
    }

    /// Lines, circles, ellipses and a rational NURBS curve in a plane give the same kinds.
    #[test]
    fn plane_curves_keep_their_kinds() {
        let mut rng = Rng::new(0x9c_0001);
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..20 {
                let f = frame(&mut rng, scale);
                let plane = Surface::Plane(Plane::new(f));
                let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
                let size = 1.0 + 4.0 * scale;
                let at = |u: f64, v: f64| o + x * (u * scale) + y * (v * scale);
                let line = Line::through(at(0.3, -0.2), at(1.1, 0.7)).unwrap();
                let pc = exact(&Curve::Line(line), &plane, span(-2.0, 3.0), size);
                assert!(matches!(pc, Curve2::Line(_)));
                // Circles and ellipses with their z with and against the plane's.
                for (zc, sense) in [
                    (z, Sense::Forward),
                    (-z, Sense::Reversed),
                    (-z, Sense::Forward),
                ] {
                    let fc = Frame::new(at(0.5, 0.25), zc, x * 0.6 + y * 0.8).unwrap();
                    let c = Circle::new(fc, mm(0.7 * scale), sense).unwrap();
                    let pc = exact(&Curve::Circle(c), &plane, span(-1.0, 7.0), size);
                    assert!(matches!(pc, Curve2::Circle(_)));
                    let e = Ellipse::new(fc, mm(0.9 * scale), mm(0.4 * scale), sense).unwrap();
                    let pc = exact(&Curve::Ellipse(e), &plane, span(0.5, 2.0), size);
                    assert!(matches!(pc, Curve2::Ellipse(_)));
                    let p = Parabola::new(fc, mm(0.3 * scale), sense).unwrap();
                    let pc = exact(&Curve::Parabola(p), &plane, span(-2.0, 1.5), size * 4.0);
                    assert!(matches!(pc, Curve2::Parabola(_)));
                    let h = Hyperbola::new(fc, mm(0.5 * scale), mm(0.2 * scale), sense).unwrap();
                    let pc = exact(&Curve::Hyperbola(h), &plane, span(-1.5, 2.0), size * 4.0);
                    assert!(matches!(pc, Curve2::Hyperbola(_)));
                }
                // A rational quarter circle.
                let w = core::f64::consts::FRAC_1_SQRT_2;
                let pts = [at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)].map(|p| [p.x, p.y, p.z]);
                let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let n = NurbsCurve::new(knots, pts.to_vec(), Some(vec![1.0, w, 1.0])).unwrap();
                let pc = exact(&Curve::Nurbs(Arc::new(n)), &plane, span(0.0, 1.0), size);
                assert!(matches!(pc, Curve2::Nurbs(_)));
            }
        }
    }

    /// A ruling of a cylinder or cone is a line of fixed `u` in the window, `v` affine,
    /// including the rulings at and just below the seam, and a cone's that reaches its apex.
    #[test]
    fn rulings_are_lines_of_fixed_u() {
        let mut rng = Rng::new(0x9c_0002);
        let phis = [0.0, 1.0, PI, -0.3, 2.0 * PI - 1e-14, -1e-15];
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..10 {
                let f = frame(&mut rng, scale);
                let r = 0.8 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let cyl = Cylinder::new(f, mm(r), sense).unwrap();
                    let cone = Cone::new(f, mm(r), 0.4, sense).unwrap();
                    let narrowing = Cone::new(f, mm(r), -0.3, sense).unwrap();
                    let axes = |s: Sense| Axes::new(&f, s);
                    let a = axes(sense);
                    for phi in phis {
                        let d = a.x * fmath::cos(phi) + a.y * fmath::sin(phi);
                        let foot = a.o + d * r;
                        let size = 1.0 + 4.0 * scale;
                        let s = Surface::Cylinder(cyl);
                        let line = Line::new(foot + a.z * (0.2 * scale), a.z * scale).unwrap();
                        let pc = exact(&Curve::Line(line), &s, span(-1.0, 2.0), size);
                        check_window(&pc, &s);
                        for c in [cone, narrowing] {
                            let k = c.slope();
                            let dir = d * k + a.z;
                            let line = Line::new(foot, dir * scale).unwrap();
                            let s = Surface::Cone(c);
                            let apex = -0.8 / k;
                            let over = if k > 0.0 {
                                span(apex, 1.0)
                            } else {
                                span(-1.0, apex)
                            };
                            let pc = exact(&Curve::Line(line), &s, over, size);
                            check_window(&pc, &s);
                        }
                    }
                }
            }
        }
    }

    fn check_window(pc: &Curve2, s: &Surface) {
        let Curve2::Line(l) = pc else {
            panic!("{pc:?}");
        };
        let p = s.domain().u.period().unwrap();
        assert!((0.0..p).contains(&l.origin().x), "{pc:?}");
        assert_eq!(l.direction().x, 0.0);
    }

    /// The refusals, each typed.
    #[test]
    fn refusals_are_typed() {
        let mut rng = Rng::new(0x9c_0003);
        let f = frame(&mut rng, 1.0);
        let (o, x, z) = (f.origin(), *f.x(), *f.z());
        let tol = res(TOL);
        let plane = Surface::Plane(Plane::new(f));
        let off = Line::new(o, x + z * 1e-3).unwrap();
        let e = pcurve_of(&Curve::Line(off), &plane, span(0.0, 1.0), tol).unwrap_err();
        assert_eq!(e.name(), "pcurve_not_on_surface");
        assert_eq!(e.kind(), ErrorKind::Refused);
        let on = Curve::Line(Line::new(o, x).unwrap());
        let e = pcurve_of(&on, &plane, span(1.0, 1.0), tol).unwrap_err();
        assert_eq!(e.name(), "pcurve_interval_empty");
        // A line skew to a cylinder's axis by 1e-3 stays within 1e-6 of it over `[-1, 1]`,
        // but it is not a ruling: the ruling's closed form misses it.
        let cyl = Surface::Cylinder(Cylinder::new(f, mm(1.0), Sense::Forward).unwrap());
        let skew = Line::new(o + x, z + *f.y() * 1e-3).unwrap();
        let e = pcurve_of(&Curve::Line(skew), &cyl, span(-1.0, 1.0), res(1e-6)).unwrap_err();
        assert_eq!(e.name(), "pcurve_inexact", "{e}");
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        // Through the chart (no other closed form here): a plane's section of a cone (an
        // ellipse), one of its hyperbolas, a small circle of a sphere tilted off its axis.
        // A curve on a NURBS surface has none.
        let y = *f.y();
        let (r, m) = (1.0, 0.5);
        let cone = Cone::new(f, mm(r), 0.4, Sense::Forward).unwrap();
        let c = cone.slope() * m;
        let y0 = r * c / (1.0 - c * c);
        let up = (y + z * m) * (1.0 / fmath::hypot(1.0, m));
        let fe = Frame::new(o + (y + z * m) * y0, x.cross(up), x).unwrap();
        let (sa, sb) = (
            r / (1.0 - c * c).sqrt(),
            r / (1.0 - c * c) * fmath::hypot(1.0, m),
        );
        let on_cone = Ellipse::new(fe, mm(sa), mm(sb), Sense::Forward).unwrap();
        let e = pcurve_of(
            &Curve::Ellipse(on_cone),
            &Surface::Cone(cone),
            span(0.0, 6.0),
            tol,
        );
        assert!(matches!(e, Ok(Curve2::OnChart(_))), "{e:?}");
        // A hyperbola on a cone (its section by a plane along the axis), named as one.
        let k = fmath::tan(0.5);
        let cone = Surface::Cone(Cone::new(f, mm(0.0), 0.5, Sense::Forward).unwrap());
        let fh = Frame::new(o + y, y, z).unwrap();
        let h = Hyperbola::new(fh, mm(1.0 / k), mm(1.0), Sense::Forward).unwrap();
        let e = pcurve_of(&Curve::Hyperbola(h), &cone, span(-1.0, 1.0), res(1e-9));
        assert!(matches!(e, Ok(Curve2::OnChart(_))), "{e:?}");
        let sphere = Surface::Sphere(Sphere::new(f, mm(1.0), Sense::Forward).unwrap());
        let n = (z + x).normalized().map(Vec3::from).unwrap();
        let small = Frame::new(o + n * 0.6, n, y).unwrap();
        let small = Curve::Circle(Circle::new(small, mm(0.8), Sense::Forward).unwrap());
        let e = pcurve_of(&small, &sphere, span(0.0, 1.0), tol);
        assert!(matches!(e, Ok(Curve2::OnChart(_))), "{e:?}");
        let nurbs = Surface::Nurbs(Arc::new(
            Plane::new(f)
                .to_nurbs(&scx_num::extent2d::Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap())
                .unwrap(),
        ));
        let e = pcurve_of(&on, &nurbs, span(0.0, 1.0), tol).unwrap_err();
        assert_eq!(
            e,
            PcurveError::NoClosedForm {
                curve: CurveKind::Line,
                surface: SurfaceKind::Nurbs
            }
        );
        assert!(e.to_string().contains("NURBS surface"), "{e}");
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        // A line on a sphere or torus leaves it; a line across a cylinder too.
        let torus = Surface::Torus(Torus::new(f, mm(3.0), mm(1.0), Sense::Forward).unwrap());
        for s in [&sphere, &torus, &cyl] {
            let e = pcurve_of(&on, s, span(-0.5, 0.5), tol).unwrap_err();
            assert_eq!(e.name(), "pcurve_not_on_surface", "{s:?}");
        }
        // A cone's ruling continued past the apex onto the other nappe leaves the domain.
        let cone = Cone::new(f, mm(1.0), 0.4, Sense::Forward).unwrap();
        let k = cone.slope();
        let line = Line::new(o + x, x * k + z).unwrap();
        let e = pcurve_of(
            &Curve::Line(line),
            &Surface::Cone(cone),
            span(-5.0, 1.0),
            tol,
        );
        assert_eq!(e.unwrap_err().name(), "pcurve_not_on_surface");
    }

    /// The pcurve is an angle line in `axis` with the other coordinate fixed, and at `t0`
    /// each periodic coordinate lies in the surface's window.
    fn check_angle_line(pc: &Curve2, axis: AngleAxis, s: &Surface, t0: f64) {
        let Curve2::AngleLine(a) = pc else {
            panic!("{pc:?}");
        };
        assert_eq!(a.axis(), axis);
        assert_eq!(a.rate(), 0.0);
        let p = pc.point(t0);
        for (c, window) in [(p.x, s.domain().u), (p.y, s.domain().v)] {
            // At the seam the rounded parameter may sit a rounding outside.
            if let ParamDomain::Periodic { period, base, .. } = window {
                let slack = 1e-15 * period;
                assert!(
                    c >= base - slack && c <= base + period + slack,
                    "{pc:?} {c} at {t0}"
                );
            }
        }
    }

    /// Intervals across the seam, past a turn, negative and short.
    const SPANS: [(f64, f64); 5] = [
        (0.0, 6.0),
        (-1.0, 2.0),
        (5.5, 13.0),
        (-20.0, -19.5),
        (3.0, 3.1),
    ];

    /// A plane's section of a cylinder through each tilt and turn about the axis, each sense
    /// of ellipse and cylinder, the ellipse's z with and against the plane's normal and its
    /// x the major or the minor axis, over intervals across the seam: an angle wave at the
    /// ellipse's own parameter, `u` in the window at the interval's start.
    #[test]
    fn cylinder_sections_are_angle_waves() {
        let mut rng = Rng::new(0x9c_0007);
        let mut n = 0;
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..4 {
                let f = frame(&mut rng, scale);
                let r = 0.8 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let a = Axes::new(&f, sense);
                    let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), sense).unwrap());
                    for (tilt, psi) in [(0.4, 0.0), (1.2, 2.5), (0.05, -1.0), (1e-9, 0.3)] {
                        let (st, ct) = (fmath::sin(tilt), fmath::cos(tilt));
                        let (sp, cp) = (fmath::sin(psi), fmath::cos(psi));
                        let normal = (a.x * cp + a.y * sp) * st + a.z * ct;
                        let w = a.z.cross(normal).normalized().map(Vec3::from).unwrap();
                        let steep = normal.cross(w);
                        let centre = a.o + a.z * (0.3 * scale);
                        let size = 1.0 + 4.0 * scale / ct;
                        for (zc, xc, sx, sy) in [
                            (normal, w, r, r / ct),
                            (-normal, w, r, r / ct),
                            (normal, steep, r / ct, r),
                            (-normal, -steep, r / ct, r),
                        ] {
                            for es in [Sense::Forward, Sense::Reversed] {
                                let fe = Frame::new(centre, zc, xc).unwrap();
                                let e = Ellipse::new(fe, mm(sx), mm(sy), es).unwrap();
                                for (lo, hi) in SPANS {
                                    let over = span(lo, hi);
                                    let pc = exact(&Curve::Ellipse(e), &cyl, over, size);
                                    let Curve2::AngleWave(wave) = pc else {
                                        panic!("{pc:?}");
                                    };
                                    let u0 = wave.point(lo).x;
                                    let period = cyl.domain().u.period().unwrap();
                                    let slack = 1e-15 * period;
                                    assert!(u0 >= -slack && u0 <= period + slack, "{wave:?}");
                                    n += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(n, 3 * 4 * 2 * 4 * 4 * 2 * SPANS.len());
    }

    /// A circle about the axis of each surface of revolution, each sense of circle and
    /// surface, its z with and against the axis, is an angle line in `u` with `v` fixed.
    #[test]
    fn parallels_are_angle_lines_in_u() {
        let mut rng = Rng::new(0x9c_0004);
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..6 {
                let f = frame(&mut rng, scale);
                let size = 1.0 + 8.0 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let a = Axes::new(&f, sense);
                    let r = 0.8 * scale;
                    let cone = Cone::new(f, mm(r), 0.4, sense).unwrap();
                    let cases: [(Surface, f64, f64); 6] = [
                        (
                            Surface::Cylinder(Cylinder::new(f, mm(r), sense).unwrap()),
                            0.3,
                            r,
                        ),
                        (Surface::Cone(cone), 0.5, r + cone.slope() * 0.5 * scale),
                        (
                            Surface::Sphere(Sphere::new(f, mm(r), sense).unwrap()),
                            0.3,
                            (0.64_f64 - 0.09).sqrt() * scale,
                        ),
                        (
                            Surface::Sphere(Sphere::new(f, mm(r), sense).unwrap()),
                            0.0,
                            r,
                        ),
                        (
                            Surface::Torus(Torus::new(f, mm(3.0 * scale), mm(r), sense).unwrap()),
                            0.5,
                            (3.0 + (0.64_f64 - 0.25).sqrt()) * scale,
                        ),
                        (
                            Surface::Torus(Torus::new(f, mm(3.0 * scale), mm(r), sense).unwrap()),
                            -0.5,
                            (3.0 - (0.64_f64 - 0.25).sqrt()) * scale,
                        ),
                    ];
                    for (s, h, rho) in cases {
                        let centre = a.o + a.z * (h * scale);
                        for zc in [a.z, -a.z] {
                            for phase in [0.0, 1.0, -2.5, PI] {
                                let xc = a.x * fmath::cos(phase) + a.y * fmath::sin(phase);
                                for cs in [Sense::Forward, Sense::Reversed] {
                                    let fc = Frame::new(centre, zc, xc).unwrap();
                                    let c = Curve::Circle(Circle::new(fc, mm(rho), cs).unwrap());
                                    for (lo, hi) in SPANS {
                                        let pc = exact(&c, &s, span(lo, hi), size);
                                        check_angle_line(&pc, AngleAxis::U, &s, lo);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// A sphere's great circle through the poles is an angle line in `v` with `u` fixed on
    /// the half it runs on, pole to pole included; across a pole it is refused at the pole.
    #[test]
    fn sphere_meridians_are_angle_lines_in_v() {
        let mut rng = Rng::new(0x9c_0005);
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..6 {
                let f = frame(&mut rng, scale);
                let size = 1.0 + 2.0 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let a = Axes::new(&f, sense);
                    let r = 0.8 * scale;
                    let s = Surface::Sphere(Sphere::new(f, mm(r), sense).unwrap());
                    for az in [0.0, 1.0, PI, -0.3, 2.0 * PI - 1e-13] {
                        let d = a.x * fmath::cos(az) + a.y * fmath::sin(az);
                        // `x = d`: latitude `+t` (forward, z = d x Z) on `d`'s half.
                        for (zc, cs) in [
                            (d.cross(a.z), Sense::Forward),
                            (-d.cross(a.z), Sense::Reversed),
                        ] {
                            let fc = Frame::new(a.o, zc, d).unwrap();
                            let c = Curve::Circle(Circle::new(fc, mm(r), cs).unwrap());
                            for (lo, hi) in [
                                (-FRAC_PI_2, FRAC_PI_2),
                                (-1.0, 0.5),
                                (2.0, 4.0),
                                (0.0, FRAC_PI_2),
                            ] {
                                let pc = exact(&c, &s, span(lo, hi), size);
                                check_angle_line(&pc, AngleAxis::V, &s, lo);
                            }
                            for (lo, hi, pole) in [
                                (0.3, 2.0, FRAC_PI_2),
                                (-2.0, 0.0, -FRAC_PI_2),
                                (1.0, 5.0, FRAC_PI_2),
                            ] {
                                let e =
                                    pcurve_of(&c, &s, span(lo, hi), res(TOL * size)).unwrap_err();
                                let PcurveError::CrossesPole { at } = e else {
                                    panic!("{e}");
                                };
                                assert!((at - pole).abs() < 1e-12, "{at} {pole}");
                                assert_eq!(e.kind(), ErrorKind::Refused);
                            }
                            // Run the other way, the latitude falls: a different sense in v.
                            let pc = exact(&c, &s, span(-0.5, 0.5), size);
                            let Curve2::AngleLine(l) = pc else { panic!() };
                            assert_eq!(l.sense(), Sense::Forward);
                        }
                    }
                }
            }
        }
    }

    /// Research 74 §83: a meridian's ends read from points a million out carry the points'
    /// rounding (`eps |o| / r`, about 1e-10 rad here), so a pole-to-pole interval may pass
    /// a pole, or both, by that much. It is the circle's pcurve, its ends moved onto the
    /// poles; past a pole by more than the rounding it is still refused, and at the origin
    /// the slack is the `atan2`'s alone, as before.
    #[test]
    fn a_far_meridian_ends_on_its_poles_within_its_points_rounding() {
        let r = 4.0;
        for (o, pass, builds) in [
            // Far out: the rounding is 4 eps (|o| + r) / r ~ 3.8e-10 rad.
            (Point3::new(1e6, -1e6, 1e6), 5e-11, true),
            (Point3::new(1e6, -1e6, 1e6), 1.5e-10, true),
            (Point3::new(1e6, -1e6, 1e6), 1e-8, false),
            // At the origin the same pass is past the slack.
            (Point3::new(1.0, -2.0, 0.5), 5e-11, false),
        ] {
            let f = Frame::new(o, Vec3::new(0.2, -0.3, 1.0), Vec3::new(1.0, 0.4, 0.1)).unwrap();
            let a = Axes::new(&f, Sense::Forward);
            let sph = Sphere::new(f, mm(r), Sense::Forward).unwrap();
            let s = Surface::Sphere(sph);
            let fc = Frame::new(a.o, a.x.cross(a.z), a.x).unwrap();
            let c = Curve::Circle(Circle::new(fc, mm(r), Sense::Forward).unwrap());
            let size = r + o.to_vec().length();
            // A half shifted past one pole, then the other, then both (an interval a hair
            // longer than a half).
            for (lo, hi) in [
                (-FRAC_PI_2 - pass, FRAC_PI_2 - pass),
                (-FRAC_PI_2 + pass, FRAC_PI_2 + pass),
                (-FRAC_PI_2 - 0.5 * pass, FRAC_PI_2 + 0.5 * pass),
            ] {
                let got = pcurve_of(&c, &s, span(lo, hi), res(TOL * size));
                if !builds {
                    assert!(
                        matches!(got, Err(PcurveError::CrossesPole { .. })),
                        "{o:?} {pass}: {got:?}"
                    );
                    continue;
                }
                let pc = got.unwrap_or_else(|e| panic!("{o:?} {pass}: {e}"));
                let Curve2::AngleLine(_) = pc else {
                    panic!("{pc:?}")
                };
                // Each end on (or within the rounding of) its pole, the curve on the circle.
                let ends =
                    [pc.point(lo).y, pc.point(hi).y].map(|v| sph.to_step(Point2::new(0.0, v)).y);
                for (lat, pole) in ends.into_iter().zip([-FRAC_PI_2, FRAC_PI_2]) {
                    assert!((lat - pole).abs() <= pass, "{lat} {pole}");
                }
                for i in 0..=20 {
                    let t = lo + (hi - lo) * f64::from(i) / 20.0;
                    let miss = (s.point(pc.point(t)) - c.point(t)).length();
                    assert!(miss <= r * pass + 1e-9, "{t}: {miss}");
                }
            }
        }
    }

    /// A torus's tube circle is an angle line in `v` with `u` fixed, over any interval.
    #[test]
    fn tube_circles_are_angle_lines_in_v() {
        let mut rng = Rng::new(0x9c_0006);
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..6 {
                let f = frame(&mut rng, scale);
                let size = 1.0 + 8.0 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let a = Axes::new(&f, sense);
                    let (big, r) = (3.0 * scale, 0.8 * scale);
                    let s = Surface::Torus(Torus::new(f, mm(big), mm(r), sense).unwrap());
                    for az in [0.0, 1.0, PI, -0.3] {
                        let d = a.x * fmath::cos(az) + a.y * fmath::sin(az);
                        for zc in [d.cross(a.z), -d.cross(a.z)] {
                            for phase in [0.0, 2.0, -1.0] {
                                let xc = d * fmath::cos(phase) + a.z * fmath::sin(phase);
                                for cs in [Sense::Forward, Sense::Reversed] {
                                    let fc = Frame::new(a.o + d * big, zc, xc).unwrap();
                                    let c = Curve::Circle(Circle::new(fc, mm(r), cs).unwrap());
                                    for (lo, hi) in SPANS {
                                        let pc = exact(&c, &s, span(lo, hi), size);
                                        check_angle_line(&pc, AngleAxis::V, &s, lo);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn window_moves_by_whole_periods() {
        let w = ParamDomain::periodic(1.0, 0.0).unwrap();
        assert_eq!(in_window(0.25, w), 0.25);
        assert_eq!(in_window(1.25, w), 0.25);
        assert_eq!(in_window(-0.75, w), 0.25);
        // Just below a whole period rounds onto the window's top: it wraps to its base.
        assert_eq!(in_window(-1e-17, w), 0.0);
        assert!((0.0..1.0).contains(&in_window(-1e-300, w)));
        assert_eq!(in_window(3.0, ParamDomain::Unbounded), 3.0);
    }

    /// Curves with no other closed form go through the chart: small circles of a sphere at
    /// many tilts, senses and spans (long ones cross the seam). Each lifts back onto the curve at fine samples, starts in the base window,
    /// and its derivative is the chain rule's.
    #[test]
    fn other_curves_go_through_the_chart() {
        let mut rng = Rng::new(0x9c_00c1);
        for _ in 0..40 {
            let f = frame(&mut rng, 1.0);
            let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
            let r = 0.5 + 2.0 * rng.next_f64();
            let sphere = Surface::Sphere(Sphere::new(f, mm(r), Sense::Forward).unwrap());
            // The circle's axis, tilted 0.3 to 1.2 off the sphere's; its centre's height
            // keeps it clear of both poles (the pole is `tilt` from the axis, the circle's
            // angular radius is acos(h)).
            let tilt = 0.3 + 0.9 * rng.next_f64();
            let n = (z * fmath::cos(tilt) + x * fmath::sin(tilt))
                .normalized()
                .unwrap();
            let n = Vec3::from(n);
            let h = fmath::cos(tilt + 0.2 + 0.3 * rng.next_f64());
            let frame = Frame::new(o + n * (r * h), n, y).unwrap();
            let rho = r * (1.0 - h * h).sqrt();
            let sense = if rng.next_u64() & 1 == 0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let c = Curve::Circle(Circle::new(frame, mm(rho), sense).unwrap());
            let lo = 6.0 * rng.next_f64() - 3.0;
            let over = span(lo, lo + 0.5 + 5.5 * rng.next_f64());
            let pc = exact(&c, &sphere, over, r);
            let Curve2::OnChart(o) = &pc else {
                panic!("{pc:?}");
            };
            let u0 = pc.point(over.min()).x;
            assert!((0.0..1.0).contains(&u0), "{u0} {:?}", o.reference());
            for i in 0..=20 {
                let t = over.min() + (over.max() - over.min()) * (f64::from(i) / 20.0);
                let j = pc.jet::<1>(t, Approach::Above);
                let sj = sphere.jet::<1>(j.point, [Approach::Above; 2]);
                let [d] = j.d;
                let chain = sj.get(1, 0).unwrap() * d.x + sj.get(0, 1).unwrap() * d.y;
                let [want] = c.jet::<1>(t, Approach::Above).d;
                assert!(
                    (chain - want).length() <= 1e-11 * r,
                    "{t}: {chain:?} {want:?}"
                );
            }
        }
    }

    /// A small circle through a sphere's pole: across it, the edge is split there; ending
    /// at it, `u` has no value at the end; the same circle clear of the pole goes through.
    #[test]
    fn a_curve_through_a_pole_is_split_there() {
        let f = Frame::WORLD;
        let (o, x, z) = (f.origin(), *f.x(), *f.z());
        let sphere = Surface::Sphere(Sphere::new(f, mm(1.0), Sense::Forward).unwrap());
        // Axis `alpha` off z, angular radius `alpha`: the circle meets the north pole at
        // `t = 0`, where its radial direction `w` points at the pole.
        let alpha: f64 = 0.7;
        let n = Vec3::from(
            (z * fmath::cos(alpha) + x * fmath::sin(alpha))
                .normalized()
                .unwrap(),
        );
        let w = Vec3::from(
            (z * fmath::sin(alpha) - x * fmath::cos(alpha))
                .normalized()
                .unwrap(),
        );
        let frame = Frame::new(o + n * fmath::cos(alpha), n, w).unwrap();
        let c = Curve::Circle(Circle::new(frame, mm(fmath::sin(alpha)), Sense::Forward).unwrap());
        assert!((c.point(0.0) - (o + z)).length() < 1e-15);
        let e = pcurve_of(&c, &sphere, span(-1.0, 1.5), res(TOL)).unwrap_err();
        let PcurveError::CrossesPole { at } = e else {
            panic!("{e:?}");
        };
        assert!(at.abs() < 1e-7, "{at}");
        let e = pcurve_of(&c, &sphere, span(0.0, 1.5), res(TOL)).unwrap_err();
        assert_eq!(e.name(), "pcurve_no_closed_form", "{e}");
        let pc = exact(&c, &sphere, span(0.5, 5.5), 1.0);
        assert!(matches!(pc, Curve2::OnChart(_)), "{pc:?}");
    }

    /// The circle on the unit sphere about the axis `alpha` off z with angular radius
    /// `beta`: it comes within angle `|alpha - beta|` of the north pole at `t = 0`.
    fn about(alpha: f64, beta: f64) -> Curve {
        let f = Frame::WORLD;
        let (o, x, z) = (f.origin(), *f.x(), *f.z());
        let n = Vec3::from(
            (z * fmath::cos(alpha) + x * fmath::sin(alpha))
                .normalized()
                .unwrap(),
        );
        let w = Vec3::from(
            (z * fmath::sin(alpha) - x * fmath::cos(alpha))
                .normalized()
                .unwrap(),
        );
        let frame = Frame::new(o + n * fmath::cos(beta), n, w).unwrap();
        Curve::Circle(Circle::new(frame, mm(fmath::sin(beta)), Sense::Forward).unwrap())
    }

    fn unit_sphere() -> Surface {
        Surface::Sphere(Sphere::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap())
    }

    /// A circle passing within `d` of the unit sphere's pole: refused as crossing it while
    /// `d` is within the tolerance (`5e-6`), accepted and lifting past it. Over a whole turn
    /// the nearest approach is at the span's ends, which is no closed form while within the
    /// tolerance. Both sides of the pole: the circle about it (`beta > alpha`, winding once)
    /// and beside it.
    #[test]
    fn near_pole_circles_are_refused_or_accepted_by_their_distance() {
        let sphere = unit_sphere();
        let tol = 5e-6;
        for d in [1e-9, 1e-8, 1e-7, 1e-6, 4e-6, 6e-6, 1e-5, 1e-4, 1e-3] {
            for sgn in [1.0, -1.0] {
                let c = about(0.7, 0.7 - sgn * d);
                for (lo, hi) in [(-1.0, 1.5), (-0.3, 0.2), (0.0, TAU)] {
                    let over = span(lo, hi);
                    let got = pcurve_of(&c, &sphere, over, res(tol));
                    if d < tol {
                        match got {
                            Err(PcurveError::CrossesPole { at }) if lo < 0.0 => {
                                assert!(at.abs() < 1e-9, "{d} {lo}: {at}");
                            }
                            Err(PcurveError::NoClosedForm { .. }) if lo == 0.0 => {}
                            other => panic!("{d} {sgn} [{lo}, {hi}]: {other:?}"),
                        }
                    } else {
                        let pc = got.unwrap_or_else(|e| panic!("{d} {sgn} [{lo}, {hi}]: {e}"));
                        assert!(matches!(pc, Curve2::OnChart(_)), "{pc:?}");
                        lifts(&c, &sphere, &pc, over, 1.0);
                        // The lift is continuous through the near approach, where the
                        // azimuth turns fastest.
                        for i in 0..=2000 {
                            let t = -1e-3 + 2e-3 * f64::from(i) / 2000.0;
                            if lo < t && t < hi {
                                let got = sphere.point(pc.point(t));
                                assert!((got - c.point(t)).length() <= 1e-12, "{d}: {t}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// A circle that stays off the pole by less than rounding can resolve: the walk gives
    /// up with [`PcurveError::Undecided`] (an axis check), not a pass. Just past it, it is
    /// accepted.
    #[test]
    fn an_approach_within_rounding_of_the_tolerance_is_undecided() {
        let sphere = unit_sphere();
        let c = about(0.7, 0.7 - 1e-3);
        let p = c.point(0.0);
        let rho = fmath::hypot(p.x, p.y);
        let e = pcurve_of(&c, &sphere, span(-1.0, 1.5), res(rho * (1.0 - 1e-15))).unwrap_err();
        let PcurveError::Undecided { at, check } = e else {
            panic!("{e:?}");
        };
        assert_eq!(check, Check::Axis);
        assert!(at.abs() < 1e-6, "{at}");
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        assert_eq!(e.name(), "pcurve_undecided");
        assert!(e.to_string().contains("axis"), "{e}");
        let pc = pcurve_of(&c, &sphere, span(-1.0, 1.5), res(rho * (1.0 - 1e-6))).unwrap();
        lifts(&c, &sphere, &pc, span(-1.0, 1.5), 1.0);
    }

    /// The walk's band rule, given straight to `certify`: the parallel at height 0.6 with a
    /// constant reference (its start), so its lifted azimuth runs from the line by the
    /// fraction of a turn swept. Just under half a turn is clear, just over is the band's
    /// refusal; a circle through the pole is a crossing.
    #[test]
    fn the_band_and_the_axis_are_certified() {
        let sphere = unit_sphere();
        let chart = sphere.chart().unwrap();
        let axes = Axes::new(chart.frame(), chart.sense());
        let periods = chart.periods();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.6), Vec3::Z, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(frame, mm(0.8), Sense::Forward).unwrap());
        let start = chart.inverse(c.point(0.0));
        for (half, want) in [(0.5 - 1e-6, Verdict::Clear), (0.5 + 1e-6, Verdict::Band)] {
            let over = span(0.0, TAU * half);
            let pc = OnChart::new(c.clone(), chart, over, [start, start]).unwrap();
            let got = certify(&c, &pc, &axes, over, 1e-9, true, periods).unwrap();
            assert_eq!(got, want, "{half}");
        }
        let c = about(0.7, 0.7);
        let over = span(-1.0, 1.5);
        let r = chart.inverse(c.point(-1.0));
        let pc = OnChart::new(c.clone(), chart, over, [r, r]).unwrap();
        let e = certify(&c, &pc, &axes, over, 1e-9, true, periods).unwrap_err();
        let PcurveError::CrossesPole { at } = e else {
            panic!("{e:?}");
        };
        assert!(at.abs() < 1e-7, "{at}");
    }

    /// The same pair gives the same pcurve, to the bit, every time.
    #[test]
    fn certified_pcurves_are_deterministic() {
        let sphere = unit_sphere();
        for d in [1e-5, 1e-3] {
            let c = about(0.7, 0.7 - d);
            let over = span(-1.0, 1.5);
            let a = pcurve_of(&c, &sphere, over, res(5e-6)).unwrap();
            let b = pcurve_of(&c, &sphere, over, res(5e-6)).unwrap();
            for i in 0..=50 {
                let t = -1.0 + 2.5 * f64::from(i) / 50.0;
                let (p, q) = (a.point(t), b.point(t));
                assert_eq!(
                    (p.x.to_bits(), p.y.to_bits()),
                    (q.x.to_bits(), q.y.to_bits())
                );
            }
        }
    }

    /// The image of `pc` lands on the surface's nearest point to the curve over a fine
    /// sampling, within `tol`.
    fn projects(curve: &Curve, surface: &Surface, pc: &Curve2, over: Extent1d, tol: f64) {
        for i in 0..=100 {
            let t = over.min() + (over.max() - over.min()) * (f64::from(i) / 100.0);
            let p = curve.point(t);
            let foot = nearest(surface, p).unwrap();
            let miss = (surface.point(pc.point(t)) - foot).length();
            assert!(miss <= tol, "{curve:?} on {surface:?} at {t}: {miss}");
        }
    }

    /// A curve off a surface by `d`, within the reach, gets its closest-point projection: a
    /// line over a plane (the affine uv), a circle round a cylinder's axis (its parallel), a
    /// circle off a cylinder's axis in a plane across it (the chart), and a great circle of
    /// a sphere of radius `r + d` (its meridian). Each is the projection to rounding, and on
    /// the surface the two functions agree.
    #[test]
    fn a_curve_off_the_surface_is_given_its_projection() {
        let d = 9e-6;
        let r = res(5e-6);
        let within = mm(1e-5);
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let line =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, d), Vec3::new(1.0, 2.0, 0.0)).unwrap());
        assert_eq!(
            pcurve_of(&line, &plane, span(0.0, 1.0), r)
                .unwrap_err()
                .name(),
            "pcurve_not_on_surface"
        );
        let pc = pcurve_of_projection(&line, &plane, span(0.0, 1.0), r, within).unwrap();
        projects(&line, &plane, &pc, span(0.0, 1.0), 1e-15);
        let on = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 2.0, 0.0)).unwrap());
        assert_eq!(
            pcurve_of_projection(&on, &plane, span(0.0, 1.0), r, within),
            pcurve_of(&on, &plane, span(0.0, 1.0), r)
        );
        let cyl = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap());
        let round = |o: Point3, rho: f64| {
            Curve::Circle(
                Circle::new(
                    Frame::new(o, Vec3::Z, Vec3::X).unwrap(),
                    mm(rho),
                    Sense::Forward,
                )
                .unwrap(),
            )
        };
        let wide = round(Point3::new(0.0, 0.0, 0.5), 1.0 + d);
        let pc = pcurve_of_projection(&wide, &cyl, span(0.0, PI), r, within).unwrap();
        assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
        projects(&wide, &cyl, &pc, span(0.0, PI), 1e-14);
        let shifted = round(Point3::new(d, 0.0, 0.5), 1.0);
        let pc = pcurve_of_projection(&shifted, &cyl, span(0.0, PI), r, within).unwrap();
        assert!(matches!(pc, Curve2::OnChart(_)), "{pc:?}");
        projects(&shifted, &cyl, &pc, span(0.0, PI), 1e-14);
        let sphere = Surface::Sphere(Sphere::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap());
        let meridian = Curve::Circle(
            Circle::new(
                Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::Z).unwrap(),
                mm(1.0 + d),
                Sense::Forward,
            )
            .unwrap(),
        );
        let over = span(0.1, PI - 0.1);
        let pc = pcurve_of_projection(&meridian, &sphere, over, r, within).unwrap();
        projects(&meridian, &sphere, &pc, over, 1e-14);
        // Pole to pole: at each pole every `u` is the one nearest point.
        let over = span(0.0, PI);
        let pc = pcurve_of_projection(&meridian, &sphere, over, r, within).unwrap();
        projects(&meridian, &sphere, &pc, over, 1e-14);
    }

    /// What it refuses: a sample past the reach, a cone's ruling stood off it (its closed
    /// form and chart keep the height, missing the nearest point by `d tan` of the
    /// half-angle), and a circle round a cylinder's axis on the axis (no one nearest point).
    #[test]
    fn a_projection_it_cannot_give_is_typed() {
        let r = res(5e-6);
        let within = mm(1e-5);
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let far = Curve::Line(Line::new(Point3::new(0.0, 0.0, 2e-5), Vec3::X).unwrap());
        let e = pcurve_of_projection(&far, &plane, span(0.0, 1.0), r, within).unwrap_err();
        assert_eq!(e.name(), "pcurve_not_on_surface");
        // A half-angle of 45 degrees, so a ruling 9e-6 off misses by 9e-6.
        let cone = Surface::Cone(
            Cone::new(
                Frame::WORLD,
                mm(1.0),
                core::f64::consts::FRAC_PI_4,
                Sense::Forward,
            )
            .unwrap(),
        );
        let n = Vec3::new(1.0, 0.0, -1.0) * (1.0 / 2.0_f64.sqrt());
        let ruling = Curve::Line(
            Line::new(
                Point3::new(1.0, 0.0, 0.0) + n * 9e-6,
                Vec3::new(1.0, 0.0, 1.0),
            )
            .unwrap(),
        );
        let e = pcurve_of_projection(&ruling, &cone, span(0.0, 1.0), r, within).unwrap_err();
        assert_eq!(e.name(), "pcurve_inexact", "{e}");
        // Past the tolerance (a radius of 5e-6 is within it, and its seam is exact) but
        // within reach: every point of the axis has a circle of feet.
        let tiny =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(8e-6), Sense::Forward).unwrap());
        let axis = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Z).unwrap());
        let e = pcurve_of_projection(&axis, &tiny, span(0.0, 1.0), r, within).unwrap_err();
        assert_eq!(e.name(), "pcurve_no_closed_form", "{e}");
    }
}
