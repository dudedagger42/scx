// Written for solidcorex. Apache-2.0.
//! The blend's net (row BL3): the surface of a [`Blend`] over a run of spine parameters as
//! one rational NURBS surface, with a certificate per span ([`Blend::to_nurbs`]).
//!
//! # The net
//!
//! `u` is the spine parameter `t`, `v` the section's own parameter `tau` on `[0, 1]`. Down
//! `v` the net is the section's exact rational form ([`Section`]): a line for a chord, a
//! rational quadratic for a circle or a conic, two quadratics for a circle past 120° at
//! some station, the degree `3n + 1` form for a Gⁿ section. Each of its homogeneous control
//! points `Q_j(t) = (w_j P_j, w_j)` is a smooth function of `t`, and along `u` the net holds
//! the cubic Hermite interpolant of each `Q_j` between the stations at the span ends, as a
//! cubic Bézier per span (`b_1 = Q(a) + h Q'(a) / 3`, `b_2 = Q(b) - h Q'(b) / 3`): the
//! interior knots have multiplicity 3 and the net is `C1` along `u` by construction, but at
//! a knot of the spine. There the spine's second derivative, and with it how fast the feet
//! run, may jump: each of the two spans reads the station's series on its own side, so the
//! net is `C0` in `u` and its normal, which the sections' rate does not enter, is continuous.
//! A station's values and derivatives are the middles of enclosures, so no fit is retried.
//!
//! # The certificate per span (04 row 93)
//!
//! Over a span `[a, b]` of width `h`:
//!
//! 1. Krawczyk's test with the spine enclosed over `[a, b]` proves a box `X` of the feet's
//!    parameters holding the station's root at every `t` of the span
//!    (`super::station::over`). Each end's own feet are proved in the box that has no other
//!    root, so the two ends' sections and the span's are of one branch, and two spans that
//!    meet at an end follow one another.
//! 2. The station's Taylor series about each `t` of the span, `x(t + s) = Σ x_k s^k`, is
//!    enclosed order by order to `k = 4`: with every coefficient below `k` known and `x_k`
//!    set to zero, the system's coefficient `k` is `c_k`, and `x_k = -J^-1 c_k` for `J` the
//!    Jacobian, enclosed over `X` and the span. The solve is the interval form of Neumaier's
//!    preconditioned bound: `Y = mid(J)^-1`, `E = I - Y J`, `e = |E|_inf < 1`,
//!    `rho = |Y c|_inf / (1 - e)`, `x_k in -Y c + E [-rho, rho]` ([`ser`] carries the
//!    series' arithmetic). Each support is read through its own formula (an analytic kind)
//!    or its knot span's polynomial (NURBS, refused where `X` meets a knot line).
//! 3. The control points `Q_j` are built from the feet, centre and radius as series, about
//!    the span's own origin `O` (so no far-away coordinate inflates them), and the Hermite
//!    remainder bounds the interpolant's gap: `|Q - H| <= h^4 / 16 |q_4|` for `q_4` the
//!    enclosed coefficient 4.
//! 4. The stored control data (`f64`) are compared with the exact Hermite data's Bézier
//!    coefficients (enclosed from the end stations, each on the span's side), so every
//!    rounding is held.
//! 5. With `dX_j` and `dw_j` the gaps of the homogeneous points and weights, `R` a bound of
//!    the exact control points' distance from `O` and `w~` the least stored weight,
//!    `|N - C| <= (max dX_j + R max dw_j) / w~` at every `(t, tau)` of the span.
//!
//! A span over the tolerance is bisected. A span is [`SpanProof::Unproven`], with the
//! distance sampled at 3 × 5 points and the cause by name ([`Undecided`]), where the
//! certificate cannot be reached: a Gⁿ section (its feet's series in two variables is not
//! yet built), a support's knot line crossed by the feet, the bisection floor, the budget.
//!
//! # Across a rail joint (row `BL45c`)
//!
//! Where the trace crossed a support's knot line ([`super::RailJoint`]), the net is built
//! by [`Blend::to_nurbs_across`]: each run between joints on the blend with the crossed
//! support cut to the piece its stations lie on, so no span meets the line, `C0` at the
//! joint, and the spans at the joint owing the spread of the sections across it.
//!
//! A spine's knot is always a span's end, beside a joint too. Where one lies within the
//! parameters a crossing is known to, the joint is at the knot (row `PF791`).
//!
//! # Fit modes (row BL26)
//!
//! [`NetFit`] is the caller's choice of what a span may spend, with no retry:
//!
//! - `Exact`: every span is held to the tolerance (the section's exact form down `v`).
//! - `Reduce { bound }`: every span is held to `bound >= tolerance`, so a smooth run has
//!   fewer spans.
//! - `Taper { bound }`: the allowance is the tolerance at the run's two ends, where the net
//!   meets a neighbour's patch or an end face, and rises linearly to `bound` at its middle.
//!   A span's allowance is the least of the two at its ends (the allowance is concave).
//!
//! A span's certificate is against its allowance, so the net is within `bound` of the
//! definition by the same certificate as `Exact`'s. A bound is a position claim, and a Gⁿ
//! section (n >= 2) is a contact claim: reduce and taper give up the tolerance's tight hold
//! on the supports, so a Gⁿ blend asked with either answers [`NetError::ContactNeedsExact`]
//! by name (62 F16) instead of building a face that no longer holds its order.
//!
//! # Edits
//!
//! [`BlendNet::edited`] gives the net over another run of the same blend: every span inside
//! the new run is kept with its certificate, and only the spans the new ends cut or add are
//! certified.
//!
//! The net is the only store of its spans: a kept span is its rows, and an end a new span
//! needs is solved again from the blend. So a net read back from its parts
//! ([`BlendNet::from_parts`]) edits as the one written does.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;

use scx_algo::krawczyk::{Invert, radii_in, scaled_contraction};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_down};
use scx_num::ring::Ring;
use scx_num::trig::Ranged;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

use super::breaks;
use super::section::SectionMemo;
use super::station::{self, Over, SizeAt};
use super::{Blend, NetJoint, Section, SectionError, Station, StationError, TangentClose};
use crate::Surface;

mod deboor;
mod ser;
mod smooth;

pub(super) use ser::K;

/// The order of the coefficient the cubic Hermite remainder reads.
pub(super) const FOURTH: usize = 4;

/// The coefficients a span end's series is taken to: those its certificate reads from the
/// end (`FOURTH..K - 1`; the last, `K - 1`, it takes over the span).
const KNOT_ORDER: usize = K - 1;
use ser::{D1, Ser};

/// The bisections below a first span, at most.
const MAX_DEPTH: usize = 12;
/// The sampled parameters per span along `u` (fractions of the span) and along `v`.
const SAMPLE_U: [f64; 3] = [0.25, 0.5, 0.75];
const SAMPLE_V: [f64; 5] = [0.0, 0.25, 0.5, 0.75, 1.0];

/// How many times its own extent a net must stand from the origin to count as far
/// ([`BlendNet::far_sampled`]): the mass crate's rule for moving a net face to its own
/// origin (74 `MR1t`), so the two agree on which nets are far.
pub const FAR_REACH: f64 = 1024.0;

/// Why a span's certificate was not reached ([`SpanProof::Unproven`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Undecided {
    /// The section has no series: a Gⁿ section on a NURBS or procedural support (no formula
    /// over the series ring), or one whose fullness is not equal area (a weight the series
    /// does not solve for).
    NoSeries,
    /// A NURBS support's knot line meets the feet over the span: the piece's polynomial
    /// would be read past its end, and the support is only `C2` across it.
    Break,
    /// The bisection floor was reached with the bound still over the tolerance, or with
    /// Krawczyk's test still failing.
    Floor,
    /// The work budget ran out before the span was certified.
    Budget,
    /// No certificate was tried: the net was built by the pin's sampled fit
    /// ([`Blend::to_nurbs_sampled`]), each span checked at its sample points only.
    Sampled,
}

impl Undecided {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::NoSeries => "no_series",
            Self::Break => "break",
            Self::Floor => "floor",
            Self::Budget => "budget",
            Self::Sampled => "sampled",
        }
    }
}

/// A span's certificate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SpanProof {
    /// Every point of the net over the span is within `bound` of the blend's surface at the
    /// same `(t, tau)`, every rounding included.
    Certified {
        /// The bound.
        bound: f64,
    },
    /// Not certified: the largest distance found at the sampled points (not a bound), and
    /// why.
    Unproven {
        /// The largest sampled distance.
        sampled: f64,
        /// Why the certificate was not reached.
        why: Undecided,
    },
    /// Over a closing piece at a tangent end ([`Blend::tangent_close`], research 80
    /// `BL52d`): the net's sections are those of balls whose offset points stand at most
    /// `gap` apart, each within `gap / 2` of tangent to both supports. That is a backward
    /// bound: it says how far the balls are from being exact, not how far the net is from
    /// the exact round, which the singular system there does not bound.
    Closing {
        /// The certified bound on the offset points' distance ([`TangentClose::gap`]).
        gap: f64,
        /// The largest distance found between the net and the closing piece's own
        /// sections at the sampled points (not a bound).
        sampled: f64,
    },
}

/// One span of the net: its run of spine parameters and its certificate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpanBound {
    along: Extent1d,
    uv: Extent2d,
    proof: SpanProof,
}

impl SpanBound {
    /// The span `lo..hi`; `None` where it has no width.
    fn new(lo: f64, hi: f64, proof: SpanProof) -> Option<Self> {
        Some(Self {
            along: Extent1d::new(lo, hi)?,
            uv: Extent2d::from_bounds(lo, 0.0, hi, 1.0)?,
            proof,
        })
    }

    /// The span's spine parameters.
    #[must_use]
    pub const fn along(&self) -> Extent1d {
        self.along
    }

    /// The span's region of the net's uv: its spine parameters by `[0, 1]`.
    #[must_use]
    pub const fn uv(&self) -> Extent2d {
        self.uv
    }

    /// The certificate.
    #[must_use]
    pub const fn proof(&self) -> SpanProof {
        self.proof
    }
}

/// What a span of the net may spend (module docs, "Fit modes"), the caller's choice.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub enum NetFit {
    /// Every span within the tolerance.
    #[default]
    Exact,
    /// Every span within `bound`, at least the tolerance.
    Reduce {
        /// The allowance of every span.
        bound: f64,
    },
    /// Within the tolerance at the run's ends, rising to `bound` at its middle.
    Taper {
        /// The allowance at the middle of the run, at least the tolerance.
        bound: f64,
    },
}

impl NetFit {
    /// The mode's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Exact => "exact",
            Self::Reduce { .. } => "reduce",
            Self::Taper { .. } => "taper",
        }
    }

    /// What a span `a..b` of the run `along` may spend at `tolerance`.
    #[must_use]
    pub fn allowance(self, tolerance: f64, along: Extent1d, a: f64, b: f64) -> f64 {
        match self {
            Self::Exact => tolerance,
            Self::Reduce { bound } => bound,
            Self::Taper { bound } => {
                let (c, half) = (along.mid(), 0.5 * along.length());
                let at = |t: f64| {
                    let s = (1.0 - (t - c).abs() / half).clamp(0.0, 1.0);
                    tolerance + (bound - tolerance) * s
                };
                at(a).min(at(b))
            }
        }
    }

    fn valid(self, tolerance: f64) -> bool {
        match self {
            Self::Exact => true,
            Self::Reduce { bound } | Self::Taper { bound } => {
                bound.is_finite() && bound >= tolerance
            }
        }
    }
}

/// Why no net was built.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NetError {
    /// The run is not finite or has no width, or the tolerance is not finite and positive.
    Refused,
    /// The station at a span end has no root ([`Blend::station_in`]).
    Station(StationError),
    /// The section at a span end cannot be built ([`Blend::section_at`]).
    Section(SectionError),
    /// A span read back as certified, or a joint beside one, is not proved against the blend
    /// ([`BlendNet::from_parts`]).
    NotProved {
        /// The span's spine parameters (the joint's twice).
        t: [f64; 2],
        /// The bound reached, over the span's allowance; infinite where none was.
        bound: f64,
    },
    /// The net's control data overflow, or a weight is not positive.
    Net(NurbsSurfaceError),
    /// The blend's section is a Gⁿ one (n >= 2) and the fit is not exact: a bound proves a
    /// position, not an order of contact with the supports (module docs, 62 F16).
    ContactNeedsExact {
        /// The fit asked.
        fit: NetFit,
        /// The section's order.
        order: super::SmoothOrder,
    },
    /// A net across a rail joint ([`Blend::to_nurbs_across`]) not proved: a support not
    /// split at the joint's line, or the sections of the stations across it not enclosed.
    Joint {
        /// The joint's spine parameter.
        t: f64,
    },
    /// A net's parts, read back, are not a net's ([`BlendNet::from_parts`]).
    Parts(PartsCause),
    /// The net's first or last knot is not the end of the run it was built over.
    Ends {
        /// The run's end.
        run: f64,
        /// The net's knot there; NaN for a net of no spans.
        knot: f64,
    },
    /// The caller's stop flag was set.
    Stopped,
}

impl NetError {
    /// The kind (62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused
            | Self::ContactNeedsExact { .. }
            | Self::Joint { .. }
            | Self::NotProved { .. }
            | Self::Parts(_)
            | Self::Ends { .. } => ErrorKind::Refused,
            Self::Station(e) => e.kind(),
            Self::Section(e) => e.kind(),
            Self::Net(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused => "blend_net_refused",
            Self::Station(_) => "blend_net_station",
            Self::Section(_) => "blend_net_section",
            Self::Net(_) => "blend_net_overflow",
            Self::ContactNeedsExact { .. } => "blend_net_contact_needs_exact",
            Self::Parts(_) => "blend_net_parts",
            Self::Joint { .. } => "blend_net_joint",
            Self::NotProved { .. } => "blend_net_not_proved",
            Self::Ends { .. } => "blend_net_ends",
            Self::Stopped => "stopped",
        }
    }
}

impl fmt::Display for NetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused => write!(f, "the blend's run or tolerance is refused"),
            Self::Station(e) => write!(f, "a span end has no station: {e}"),
            Self::Section(e) => write!(f, "a span end has no section: {e}"),
            Self::Net(e) => write!(f, "the blend's net cannot be built: {e}"),
            Self::ContactNeedsExact { fit, order } => write!(
                f,
                "a {order} section holds its contact only with fit exact, not {}",
                fit.name()
            ),
            Self::Joint { t } => {
                write!(f, "the net across the rail joint at t = {t} is not proved")
            }
            Self::NotProved { t: [a, b], bound } => write!(
                f,
                "the stored net is not proved over t = [{a}, {b}]: the bound reached is {bound:e}"
            ),
            Self::Parts(c) => write!(f, "the stored net is not a blend's: {}", c.name()),
            Self::Ends { run, knot } => {
                write!(f, "the net's end knot {knot} is not its run's end {run}")
            }
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

impl std::error::Error for NetError {}

impl From<Stopped> for NetError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// The net's form down `v` (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Layout {
    Chord,
    Arc,
    TwoArcs,
    Conic(f64),
    Smooth(usize),
}

impl Layout {
    /// The control points down `v`.
    const fn controls(self) -> usize {
        match self {
            Self::Chord => 2,
            Self::Arc | Self::Conic(_) => 3,
            Self::TwoArcs => 5,
            Self::Smooth(n) => 3 * n + 2,
        }
    }

    /// The knot vector down `v`.
    fn knots(self) -> (usize, Vec<f64>) {
        if self == Self::TwoArcs {
            (2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0])
        } else {
            let p = self.controls() - 1;
            let mut k = vec![0.0; p + 1];
            k.extend(core::iter::repeat_n(1.0, p + 1));
            (p, k)
        }
    }
}

/// A homogeneous control point `(w P, w)`.
type Hom<T> = [T; 4];
/// A knot's control points and their derivatives along `t`, enclosed about the knot's
/// own origin (row `MR1z`): its station's centre, so neither carries the rounding of a far
/// coordinate through the weights' enclosure.
#[derive(Debug, Clone, PartialEq)]
struct Enclosed {
    /// The origin the points are about.
    origin: Vec3,
    /// The box the feet's parameters were proved in, with the arcs about them.
    root: [Ivl; 4],
    q: Vec<Hom<Ivl>>,
    dq: Vec<Hom<Ivl>>,
    /// The points' Taylor coefficients from the fourth up (`FOURTH..KNOT_ORDER`), which bound a
    /// span's remainder from its ends.
    high: Vec<[Hom<Ivl>; KNOT_ORDER - FOURTH]>,
}

/// A scalar the sections' formulas run in: `f64` at a station, [`Ser`] over a span.
trait Field: Ring + core::ops::Neg<Output = Self> {
    fn root(self) -> Self;
}

impl Field for f64 {
    fn root(self) -> Self {
        sqrt(self)
    }
}

impl Field for Ivl {
    fn root(self) -> Self {
        self.sqrt()
    }
}

impl Field for Ser {
    fn root(self) -> Self {
        self.sqrt()
    }
}

/// A station's feet, centre and radius in a scalar.
struct Feet<T> {
    f: [Vec3<T>; 2],
    c: Vec3<T>,
    r: T,
    /// The unit normals towards the ball at the feet: the radii are `-r m`, which a series
    /// over a span holds without the span's own travel (`f - c` would double it).
    m: [Vec3<T>; 2],
    /// Whether the radius runs to zero at an end of the blend's law: the section is then
    /// read by the normals `m`, which the ball of no radius keeps ([`apex_by_normals`]).
    vanishes: bool,
}

fn lifted<T: Ring>(v: Vec3) -> Vec3<T> {
    Vec3::new(T::lift(v.x), T::lift(v.y), T::lift(v.z))
}

fn hom<T: Ring>(p: Vec3<T>, w: T) -> Hom<T> {
    [p.x * w, p.y * w, p.z * w, w]
}

/// The apex where the tangents at `c + a` and `c + b` meet, and `cos(theta / 2)`.
fn apex<T: Field>(c: Vec3<T>, a: Vec3<T>, b: Vec3<T>, r: T) -> (Vec3<T>, T) {
    let m = a + b;
    let mm = m.dot(m);
    let half = mm.root() / (T::lift(2.0) * r);
    (c + m * (T::lift(2.0) * r * r / mm), half)
}

/// [`apex`] with its radii `a = -r m`, `b = -r n` by the unit normals `m` and `n`: the
/// radius divides nothing, so it may be zero, where the three control points are one.
fn apex_by_normals<T: Field>(c: Vec3<T>, m: Vec3<T>, n: Vec3<T>, r: T) -> (Vec3<T>, T) {
    let s = m + n;
    let ss = s.dot(s);
    (c - s * (T::lift(2.0) * r / ss), ss.root() / T::lift(2.0))
}

/// The control points of `layout` at the feet `feet`, about the origin `o`; `None` for a
/// Gⁿ section (read from [`Blend::section_at`]).
fn controls<T: Field>(layout: Layout, feet: &Feet<T>, o: Vec3) -> Option<Vec<Hom<T>>> {
    let o = lifted::<T>(o);
    let one = T::lift(1.0);
    let [f1, f2] = feet.f;
    let (c, r) = (feet.c, feet.r);
    let (a, b) = (f1 - c, f2 - c);
    let (f1, f2, c) = (f1 - o, f2 - o, c - o);
    let [m1, m2] = feet.m;
    let tip = |a, b, m, n| {
        if feet.vanishes {
            apex_by_normals(c, m, n, r)
        } else {
            apex(c, a, b, r)
        }
    };
    Some(match layout {
        Layout::Chord => vec![hom(f1, one), hom(f2, one)],
        Layout::Arc => {
            let (p, h) = tip(a, b, m1, m2);
            vec![hom(f1, one), hom(p, h), hom(f2, one)]
        }
        Layout::Conic(k) => {
            let (p, _) = tip(a, b, m1, m2);
            vec![hom(f1, one), hom(p, T::lift(k)), hom(f2, one)]
        }
        Layout::TwoArcs => {
            // the middle radius, and the unit normal it is `-r` times
            let (mid, n) = if feet.vanishes {
                let s = m1 + m2;
                let n = s * (one / s.dot(s).root());
                (n * -r, n)
            } else {
                let m = a + b;
                (m * (r / m.dot(m).root()), m1)
            };
            let (p1, h1) = tip(a, mid, m1, n);
            let (p2, h2) = tip(mid, b, n, m2);
            vec![
                hom(f1, one),
                hom(p1, h1),
                hom(c + mid, one),
                hom(p2, h2),
                hom(f2, one),
            ]
        }
        Layout::Smooth(_) => return None,
    })
}

/// The feet of the station `s` of `blend`; the normals are its radii's, or where the
/// radius runs to zero the supports' own there.
fn station_feet(blend: &Blend, s: &Station) -> Feet<f64> {
    let [f1, f2] = s.feet();
    let (f, c, [r1, r2]) = (
        [f1 - Point3::ORIGIN, f2 - Point3::ORIGIN],
        s.centre() - Point3::ORIGIN,
        s.offsets(),
    );
    let [p1, p2] = f;
    let vanishes = blend.vanishes();
    let own = vanishes
        .then(|| station::feet_at(blend, s.t(), s.uv()))
        .flatten();
    Feet {
        f,
        c,
        r: r1,
        m: own.map_or_else(
            || [(c - p1) * (1.0 / r1), (c - p2) * (1.0 / r2)],
            |own| own.m,
        ),
        vanishes,
    }
}

/// The control points of the section at the station `s`, in `f64`.
fn section_controls(
    blend: &Blend,
    layout: Layout,
    s: &Station,
    memo: &mut SectionMemo,
) -> Result<Vec<Hom<f64>>, NetError> {
    if let Some(c) = controls(layout, &station_feet(blend, s), Vec3::new(0.0, 0.0, 0.0)) {
        return Ok(c);
    }
    let curve = blend.section_at(s, memo).map_err(NetError::Section)?;
    let c = curve.curve();
    let w = c.weights();
    Ok(c.points()
        .iter()
        .enumerate()
        .map(|(j, &[x, y, z])| {
            let wj = w.and_then(|w| w.get(j)).copied().unwrap_or(1.0);
            [x * wj, y * wj, z * wj, wj]
        })
        .collect())
}

// ------------------------------------------------------------------- the series solve

/// The surface `s` and its first partials as series, at the feet's series `u`, `v`; `None`
/// where the box leaves the home piece or the kind has no formula over a ring.
fn surface_series(s: &Surface, near: Point2, u: Ser, v: Ser) -> Option<[Vec3<Ser>; 3]> {
    if !station::in_piece(s, near, u.value(), v.value()) {
        return None;
    }
    let (du, dv) = (D1::variable(u, 0), D1::variable(v, 1));
    let p: [D1<Ser>; 3] = match s {
        Surface::Plane(k) => k.eval(du, dv, near).to_array(),
        Surface::Cylinder(k) => k.eval(du, dv, near).to_array(),
        Surface::Cone(k) => k.eval(du, dv, near).to_array(),
        Surface::Sphere(k) => k.eval(du, dv, near).to_array(),
        Surface::Torus(k) => k.eval(du, dv, near).to_array(),
        Surface::Nurbs(n) => deboor::point(n, near, du, dv)?,
        Surface::Procedural(_) => return None,
    };
    let [x, y, z] = p;
    Some([
        Vec3::new(x.f, y.f, z.f),
        Vec3::new(x.u, y.u, z.u),
        Vec3::new(x.v, y.v, z.v),
    ])
}

/// The spine's point and derivative as series over `ts`, and the spine parameter's own.
type SpineSer = (Vec3<Ser>, Vec3<Ser>, Ser);

/// The spine's point and derivative as series over `ts`, and the parameter itself (`t`:
/// value `ts`, slope 1), which a law of the size is evaluated in; on `side` where `ts` is a
/// point ([`station::spine_over`]).
fn spine_series(spine: &Curve, ts: Ivl, side: Approach) -> SpineSer {
    let j = station::spine_over::<K>(spine, ts, side);
    let fact: [f64; K] = core::array::from_fn(|k| (1..=k).map(|i| i as f64).product());
    let coef = |k: usize| -> Vec3<Ivl> {
        let d =
            j.d.get(k)
                .copied()
                .unwrap_or_else(|| Vec3::new(Ivl::whole(), Ivl::whole(), Ivl::whole()));
        let f = Ivl::from(fact.get(k).copied().unwrap_or(f64::NAN));
        Vec3::new(d.x / f, d.y / f, d.z / f)
    };
    let p = j.point;
    let c = |pick: fn(Vec3<Ivl>) -> Ivl, at: Ivl| -> Ser {
        Ser::of(core::array::from_fn(|k| match k.checked_sub(1) {
            None => at,
            Some(k1) => {
                pick(coef(k1)) * Ivl::from(fact.get(k1).copied().unwrap_or(f64::NAN))
                    / Ivl::from(fact.get(k).copied().unwrap_or(f64::NAN))
            }
        }))
    };
    let point = Vec3::new(c(|v| v.x, p.x), c(|v| v.y, p.y), c(|v| v.z, p.z));
    let d =
        |pick: fn(Vec3<Ivl>) -> Ivl| -> Ser { Ser::of(core::array::from_fn(|k| pick(coef(k)))) };
    let t = core::array::from_fn(|k| match k {
        0 => ts,
        1 => Ivl::from(1.0),
        _ => Ivl::from(0.0),
    });
    (
        point,
        Vec3::new(d(|v| v.x), d(|v| v.y), d(|v| v.z)),
        Ser::of(t),
    )
}

/// The station's system at the feet's series `x`: its value and the feet.
fn system_series(
    blend: &Blend,
    homes: [Point2; 2],
    x: &[Ser; 4],
    spine: &SpineSer,
) -> Option<([Ser; 4], Feet<Ser>)> {
    let [s1, s2] = blend.supports();
    let [u1, v1, u2, v2] = *x;
    let [h1, h2] = homes;
    let foot = |s: &super::Support, near, u, v| -> Option<(Vec3<Ser>, Vec3<Ser>)> {
        let [p, su, sv] = surface_series(s.surface(), near, u, v)?;
        let n = su.cross(sv);
        let k = Ser::lift(s.side().sign()) / n.dot(n).sqrt();
        Some((p, n * k))
    };
    let (p1, m1) = foot(s1, h1, u1, v1)?;
    let (p2, m2) = foot(s2, h2, u2, v2)?;
    // the spine's series to the feet's order: no coefficient past it is read
    let n = x.iter().map(Ser::order).max().unwrap_or(K);
    let (c, d, t) = *spine;
    let (c, d, t) = (
        c.map(|s| s.to_order(n)),
        d.map(|s| s.to_order(n)),
        t.to_order(n),
    );
    let (r, r2) = match station::size_at(blend.size(), t) {
        SizeAt::Radii(r1, r2) => (r1, r2),
        SizeAt::Width(w) => {
            let g = m1 - m2;
            let r = w / g.dot(g).sqrt();
            (r, r)
        }
        SizeAt::Setbacks(d1, d2) => {
            let q = m1.dot(m2);
            let s = (Ser::lift(1.0) - q * q).sqrt();
            ((d2 + d1 * q) / s, (d1 + d2 * q) / s)
        }
    };
    let (o1, o2) = (p1 + m1 * r, p2 + m2 * r2);
    let g = o1 - o2;
    let f = [g.x, g.y, g.z, (o1 - c).dot(d)];
    let feet = Feet {
        f: [p1, p2],
        c: (o1 + o2) * Ser::lift(0.5),
        r,
        m: [m1, m2],
        vanishes: blend.vanishes(),
    };
    f.iter().all(Ser::is_finite).then_some((f, feet))
}

fn dot_ivl(a: [f64; 4], b: [Ivl; 4]) -> Ivl {
    a.iter()
        .zip(b)
        .fold(Ivl::from(0.0), |s, (&x, y)| s + Ivl::from(x) * y)
}

/// The control points of `layout` over the span `sol` is about, relative to `o`, enclosed
/// (series in the spine parameter).
fn exact_controls(
    blend: &Blend,
    layout: Layout,
    sol: &Solved,
    o: Vec3,
    memo: &mut SectionMemo,
) -> Result<Vec<Hom<Ser>>, smooth::Fail> {
    match layout {
        Layout::Smooth(n) => smooth::controls(blend, n, sol, o, memo),
        _ => controls(layout, &sol.feet, o).ok_or(smooth::Fail::NoSeries),
    }
}

/// The station's series over a span: the feet's parameters, the feet and ball, the spine's
/// point and tangent, and the homes of the supports' patches.
struct Solved {
    x: [Ser; 4],
    feet: Feet<Ser>,
    spine: SpineSer,
    homes: [Point2; 2],
}

/// The station's series over `ts` (module docs, step 2), from the box and Jacobian `ov`
/// Krawczyk's test proved about `home` on the same `side`, with the series of the feet's
/// parameters.
fn station_solved(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
    home: [f64; 4],
    ov: &Over,
    order: usize,
) -> Option<Solved> {
    let [a, b, c, d] = home;
    let homes = [Point2::new(a, b), Point2::new(c, d)];
    let spine = spine_series(blend.spine(), ts, side);
    let x = feet_series(blend, homes, &spine, ov, order)?;
    system_series(blend, homes, &x, &spine).map(|(_, feet)| Solved {
        x,
        feet,
        spine,
        homes,
    })
}

/// The feet's parameters' Taylor coefficients `x_0 .. x_K` about each `t` of `ts`, per
/// unknown (`u1, v1, u2, v2`), enclosed (module docs, step 2): the rail's certificate reads
/// the same series the net's does (row BL6). Only the first `order` are worked; from there
/// on each coefficient is the whole line. `side` as in [`station::spine_over`].
pub(super) fn feet_coefficients(
    blend: &Blend,
    ts: Ivl,
    home: [f64; 4],
    ov: &Over,
    side: Approach,
    order: usize,
) -> Option<[[Ivl; K]; 4]> {
    let [a, b, c, d] = home;
    let homes = [Point2::new(a, b), Point2::new(c, d)];
    let spine = spine_series(blend.spine(), ts, side);
    feet_series(blend, homes, &spine, ov, order)
        .map(|x| x.map(|s| core::array::from_fn(|k| s.at(k))))
}

/// The station's system's derivative along `t` at the feet's parameters `x`, held fixed,
/// enclosed for every `t` of `ts`: the slope of the centred form a span's box test reads
/// the system over its run by (row BL6).
pub(super) fn system_slope(blend: &Blend, ts: Ivl, x: [f64; 4]) -> Option<[Ivl; 4]> {
    let [a, b, c, d] = x;
    let homes = [Point2::new(a, b), Point2::new(c, d)];
    let spine = spine_series(blend.spine(), ts, Approach::Above);
    let xs = x.map(|v| Ser::constant(Ivl::from(v)));
    let (f, _) = system_series(blend, homes, &xs, &spine)?;
    Some(f.map(|s| s.at(1)))
}

/// The feet's parameters as series (module docs, step 2).
fn feet_series(
    blend: &Blend,
    homes: [Point2; 2],
    spine: &SpineSer,
    ov: &Over,
    order: usize,
) -> Option<[Ser; 4]> {
    let y = ov
        .columns
        .map(|col| col.map(Ivl::mid))
        .inverse_of_columns()?;
    // E = I - Y J, J by columns: (Y J)[i][k] = row i of Y . column k of J
    let mut e = [[Ivl::from(0.0); 4]; 4];
    for (i, (er, yr)) in e.iter_mut().zip(&y).enumerate() {
        for (k, (ek, col)) in er.iter_mut().zip(&ov.columns).enumerate() {
            let id = if i == k { 1.0 } else { 0.0 };
            *ek = Ivl::from(id) - dot_ivl(*yr, *col);
        }
    }
    let norm = e
        .iter()
        .map(|r| {
            r.iter()
                .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()))
                .hi
        })
        .fold(0.0_f64, f64::max);
    // the same with each unknown measured as the distance it moves its foot: the rows' sums
    // alone depend on the units the supports' parameters are in
    let scaled = station::foot_scales(&ov.columns)
        .map(|d| (d, scaled_contraction(&e, &d)))
        .filter(|&(_, n)| n < 1.0);
    if !(norm < 1.0) && scaled.is_none() {
        return None;
    }
    let order = order.clamp(1, K);
    let mut x = ov.root.map(|r| Ser::constant(r).to_order(order));
    for k in 1..order {
        // the coefficient `k` reads the series to `sigma^k` only
        let held = x.map(|s| s.to_order(k + 1));
        let (f, _) = system_series(blend, homes, &held, spine)?;
        let ck = f.map(|s| s.at(k));
        let yc = y.map(|r| dot_ivl(r, ck));
        // `|x_k| <= r_j` in each norm that contracts (`radii_in`): 1 - norm rounded down
        let radius = |d: Option<&[f64; 4]>, norm: f64| -> [f64; 4] {
            radii_in(&yc.map(Ivl::mag), round_down(1.0 - norm), d)
        };
        let mut reach = if norm < 1.0 {
            radius(None, norm)
        } else {
            [f64::INFINITY; 4]
        };
        if let Some((d, n)) = scaled {
            for (r, s) in reach.iter_mut().zip(radius(Some(&d), n)) {
                *r = r.min(s);
            }
        }
        let ball = reach.map(|r| Ivl::new(-r, r));
        for ((xi, yci), er) in x.iter_mut().zip(yc).zip(&e) {
            let spread = er
                .iter()
                .zip(ball)
                .fold(Ivl::from(0.0), |s, (&eik, b)| s + eik * b);
            let v = -yci + spread;
            if !v.is_finite() {
                return None;
            }
            if let Some(slot) = xi.c.get_mut(k) {
                *slot = v;
            }
        }
    }
    Some(x)
}

// ------------------------------------------------------------------- the stations

/// How a net's spans are decided: by their certificates, or by the pin's sampled fit
/// ([`Blend::to_nurbs_sampled`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum How {
    Certified,
    Sampled,
}

/// A span end: its station's feet parameters and the section's control points, as stored
/// (`f64`), with what each side's span reads.
#[derive(Debug, Clone, PartialEq)]
struct Knot {
    t: f64,
    x: [f64; 4],
    q: Vec<Hom<f64>>,
    /// What the span above reads, and the one below but where `before` is given.
    after: Side,
    /// What the span below reads at a knot of the spine: the spine's derivatives may jump
    /// there (which of them do is the knot's multiplicity's), and the sections' with them.
    before: Option<Side>,
}

impl Knot {
    /// The side the span below reads.
    fn below(&self) -> &Side {
        self.before.as_ref().unwrap_or(&self.after)
    }
}

/// One side of a span end: the control points' derivatives along `t` there, as stored, and,
/// where the series was reached, what is enclosed on that side.
#[derive(Debug, Clone, PartialEq)]
struct Side {
    dq: Vec<Hom<f64>>,
    exact: Option<Enclosed>,
}

fn station_x(s: &Station) -> [f64; 4] {
    let [p, q] = s.uv();
    [p.x, p.y, q.x, q.y]
}

/// The span end at `t`: from the station's series at the point where it is reached, else
/// the section's control points with central differences.
fn knot(
    blend: &Blend,
    layout: Layout,
    t: f64,
    memo: &mut SectionMemo,
    how: How,
) -> Result<Knot, NetError> {
    let s = station::solve(blend, t).map_err(NetError::Station)?;
    let x = station_x(&s);
    if how == How::Sampled {
        return sampled_knot(blend, layout, t, &s, x, memo);
    }
    let ts = Ivl::from(t);
    // enclosed about the station's centre (row `MR1z`): an enclosure about the world's origin
    // carries each weight's width times the distance, so far out it is wider than any
    // allowance; the stored points are the middles moved back by their weights
    let origin = s.centre() - Point3::ORIGIN;
    let world = |h: &Hom<Ivl>| -> Hom<f64> {
        let [x, y, z, w] = h.map(Ivl::mid);
        [x + w * origin.x, y + w * origin.y, z + w * origin.z, w]
    };
    let mut side = |approach: Approach| -> Option<(Vec<Hom<f64>>, Side)> {
        let ov = station::over(blend, ts, approach, x)?;
        let sol = station_solved(blend, ts, approach, x, &ov, KNOT_ORDER)?;
        let c = exact_controls(blend, layout, &sol, origin, memo).ok()?;
        if c.len() != layout.controls() {
            return None;
        }
        let e = Enclosed {
            origin,
            root: ov.root,
            q: c.iter().map(|h| h.map(|s| s.at(0))).collect(),
            dq: c.iter().map(|h| h.map(|s| s.at(1))).collect(),
            high: c
                .iter()
                .map(|h| core::array::from_fn(|j| h.map(|s| s.at(FOURTH + j))))
                .collect(),
        };
        let dq = e.dq.iter().map(world).collect();
        Some((e.q.iter().map(world).collect(), Side { dq, exact: Some(e) }))
    };
    if let Some((q, after)) = side(Approach::Above) {
        if !breaks::at_spine_knot(blend.spine(), t) {
            return Ok(Knot {
                t,
                x,
                q,
                after,
                before: None,
            });
        }
        if let Some((_, before)) = side(Approach::Below) {
            return Ok(Knot {
                t,
                x,
                q,
                after,
                before: Some(before),
            });
        }
    }
    sampled_knot(blend, layout, t, &s, x, memo)
}

/// The span end at `t` from the station `s` there in `f64`: the section's control points,
/// with central differences along `t` (the pin's sampled fit reads no enclosure).
fn sampled_knot(
    blend: &Blend,
    layout: Layout,
    t: f64,
    s: &Station,
    x: [f64; 4],
    memo: &mut SectionMemo,
) -> Result<Knot, NetError> {
    let q = section_controls(blend, layout, s, memo)?;
    let step = 1.0e-5 * t.abs().max(1.0);
    let mut side = |dt: f64| -> Option<Vec<Hom<f64>>> {
        let s = station::solve(blend, t + dt).ok()?;
        section_controls(blend, layout, &s, memo).ok()
    };
    let (lo, hi) = (side(-step), side(step));
    let diff = |a: &[Hom<f64>], b: &[Hom<f64>], h: f64| -> Vec<Hom<f64>> {
        a.iter()
            .zip(b)
            .map(|(p, q)| {
                core::array::from_fn(|i| {
                    (q.get(i).copied().unwrap_or(0.0) - p.get(i).copied().unwrap_or(0.0)) / h
                })
            })
            .collect()
    };
    let dq = match (lo, hi) {
        (Some(l), Some(h)) => diff(&l, &h, 2.0 * step),
        (None, Some(h)) => diff(&q, &h, step),
        (Some(l), None) => diff(&l, &q, step),
        (None, None) => vec![[0.0; 4]; q.len()],
    };
    Ok(Knot {
        t,
        x,
        q,
        after: Side { dq, exact: None },
        before: None,
    })
}

/// The stored Bézier coefficients of the span `a..b`, per control point down `v`: the one
/// rule the net is built by and the certificate reads.
fn coefs(a: &Knot, b: &Knot) -> [Vec<Hom<f64>>; 4] {
    let h3 = (b.t - a.t) / 3.0;
    let step = |q: &[Hom<f64>], dq: &[Hom<f64>], s: f64| -> Vec<Hom<f64>> {
        q.iter()
            .zip(dq)
            .map(|(p, d)| {
                core::array::from_fn(|i| {
                    p.get(i).copied().unwrap_or(f64::NAN)
                        + s * d.get(i).copied().unwrap_or(f64::NAN)
                })
            })
            .collect()
    };
    [
        a.q.clone(),
        step(&a.q, &a.after.dq, h3),
        step(&b.q, &b.below().dq, -h3),
        b.q.clone(),
    ]
}

/// Every stored weight of the span positive and every value finite.
fn coefs_valid(c: &[Vec<Hom<f64>>; 4]) -> bool {
    c.iter()
        .flatten()
        .all(|h| h.iter().all(|x| x.is_finite()) && h.get(3).is_some_and(|&w| w > 0.0))
}

// ------------------------------------------------------------------- the certificate

/// What one span's certificate came to.
enum Cert {
    Within(f64),
    /// Over the allowance: the bound where one was reached (else infinite).
    Over(f64),
    Failed(Undecided),
}

fn mag3(v: [Ivl; 3]) -> Ivl {
    v.iter()
        .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()).sqr())
        .sqrt()
}

/// Whether the hull of the feet's parameters at `a`, `b` and `x` leaves a NURBS support's
/// home piece.
fn crosses(blend: &Blend, a: &Knot, b: &Knot, x: [f64; 4]) -> bool {
    let hull = |i: usize| {
        let pick = |v: [f64; 4]| v.get(i).copied().unwrap_or(f64::NAN);
        let (p, q, r) = (pick(a.x), pick(b.x), pick(x));
        Ivl::new(p.min(q).min(r), p.max(q).max(r))
    };
    let [s1, s2] = blend.supports();
    let [h0, h1, h2, h3] = x;
    !(station::in_piece(s1.surface(), Point2::new(h0, h1), hull(0), hull(1))
        && station::in_piece(s2.surface(), Point2::new(h2, h3), hull(2), hull(3)))
}

/// The fourth Taylor coefficient of a control point's series `q` over a span, each
/// coordinate's magnitude bounded: the series' own fourth over the span, or (where less)
/// from the nearer end, the fourth's Taylor polynomial there (`C(4 + j, 4) q_(4+j)` times
/// `(h / 2)^j`, at a point, so tight) with the last coefficient's term taken over the span
/// (Taylor's theorem: the fourth's `j`-th derivative over `j!` is `C(4 + j, 4) q_(4+j)`). A
/// series over a span overestimates its higher coefficients many times over (each is the
/// box's wrapping of the ones below); the ends' are not, and the span's enters times
/// `(h / 2)^(K - 5)` (row `BL7n-tm`).
fn fourth_over(
    q: &Hom<Ser>,
    a: &[Hom<Ivl>; KNOT_ORDER - FOURTH],
    b: &[Hom<Ivl>; KNOT_ORDER - FOURTH],
    half: Ivl,
) -> Hom<Ivl> {
    core::array::from_fn(|i| {
        let s = q.get(i).copied().unwrap_or_else(Ser::undefined);
        let own = s.at(FOURTH).mag();
        let end = |e: &[Hom<Ivl>; KNOT_ORDER - FOURTH]| -> Ivl {
            let mut sum = Ivl::from(0.0);
            let mut reach = Ivl::from(1.0);
            let mut binom = 1.0_f64;
            for j in 0..K - FOURTH {
                let c = if j < KNOT_ORDER - FOURTH {
                    e.get(j)
                        .and_then(|h| h.get(i))
                        .copied()
                        .unwrap_or_else(Ivl::whole)
                } else {
                    s.at(K - 1)
                };
                sum = sum + Ivl::from(binom) * Ivl::from(c.mag()) * reach;
                reach = reach * half;
                // C(4 + j + 1, 4) = C(4 + j, 4) (5 + j) / (j + 1), exact in f64 here
                binom = binom * (5 + j) as f64 / (j + 1) as f64;
            }
            sum
        };
        let ends = end(a).hull(end(b));
        // `min` passes over a NaN to the other bound
        let m = own.min(ends.hi);
        if m.is_finite() {
            Ivl::new(-m, m)
        } else {
            Ivl::whole()
        }
    })
}

/// The certificate of the span `a..b` holding the Bézier rows `stored` (module docs): those a
/// net being built lays there ([`coefs`]), or those of a net read back ([`BlendNet::from_parts`]).
fn certify(
    blend: &Blend,
    layout: Layout,
    a: &Knot,
    b: &Knot,
    stored: &[Vec<Hom<f64>>; 4],
    allow: f64,
    memo: &mut SectionMemo,
) -> Cert {
    if matches!(layout, Layout::Smooth(_)) && !smooth::has_series(blend) {
        return Cert::Failed(Undecided::NoSeries);
    }
    let (Some(ea), Some(eb)) = (&a.after.exact, &b.below().exact) else {
        return Cert::Failed(Undecided::Break);
    };
    // a build's spans end at every knot of the spine; a net read back may not have
    if breaks::spine_knots(blend.spine(), a.t, b.t)
        .next()
        .is_some()
    {
        return Cert::Failed(Undecided::Break);
    }
    if !coefs_valid(stored) {
        return Cert::Over(f64::INFINITY);
    }
    let mid = 0.5 * (a.t + b.t);
    let Ok(sm) = station::solve(blend, mid) else {
        return Cert::Over(f64::INFINITY);
    };
    let x = station_x(&sm);
    let o = sm.centre() - Point3::ORIGIN;
    let ts = Ivl::new(a.t, b.t);
    let Some(ov) = station::over(blend, ts, Approach::Above, x) else {
        return if crosses(blend, a, b, x) {
            Cert::Failed(Undecided::Break)
        } else {
            Cert::Over(f64::INFINITY)
        };
    };
    // the ends' sections are the span's: each end's feet in the box where the span's have one
    // root
    let homes = breaks::homes(blend, x);
    let on_branch = [(a.x, ea), (b.x, eb)].into_iter().all(|(at, e)| {
        let one = [Ivl::from(1.0); 4];
        breaks::carried(homes, breaks::homes(blend, at), e.root, one)
            .is_some_and(|(root, _)| breaks::within(root, ov.region))
    });
    if !on_branch {
        return Cert::Over(f64::INFINITY);
    }
    let Some(sol) = station_solved(blend, ts, Approach::Above, x, &ov, K) else {
        return Cert::Over(f64::INFINITY);
    };
    let exact = match exact_controls(blend, layout, &sol, o, memo) {
        Ok(c) => c,
        Err(smooth::Fail::NoSeries) => return Cert::Failed(Undecided::NoSeries),
        Err(smooth::Fail::Over) => return Cert::Over(f64::INFINITY),
    };
    let h = Ivl::from(b.t) - Ivl::from(a.t);
    let h3 = h / Ivl::from(3.0);
    let h4 = (h.sqr().sqr() / Ivl::from(16.0)).hi;
    let half = h / Ivl::from(2.0);
    // a homogeneous point about `from` moved to be about `o`: `x - w (o - from)`, the move
    // enclosed, so a knot's points (about its own centre) and the stored world points
    // (about the origin) are compared about the span's `o`
    let shift_from = |p: Hom<Ivl>, from: Vec3| -> Hom<Ivl> {
        let [x, y, z, w] = p;
        let by = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
        [
            x - w * by(o.x, from.x),
            y - w * by(o.y, from.y),
            z - w * by(o.z, from.z),
            w,
        ]
    };
    let world = Vec3::new(0.0, 0.0, 0.0);
    let (sa, sb) = (
        |p: Hom<Ivl>| shift_from(p, ea.origin),
        |p: Hom<Ivl>| shift_from(p, eb.origin),
    );
    let add = |p: Hom<Ivl>, d: Hom<Ivl>, s: Ivl| -> Hom<Ivl> {
        core::array::from_fn(|i| {
            p.get(i).copied().unwrap_or_else(Ivl::whole)
                + s * d.get(i).copied().unwrap_or_else(Ivl::whole)
        })
    };
    let (mut dx, mut dw, mut reach, mut least) = (
        Ivl::from(0.0),
        Ivl::from(0.0),
        Ivl::from(0.0),
        f64::INFINITY,
    );
    for (j, q) in exact.iter().enumerate() {
        let [x, y, z, w] = q.map(|s| s.at(0));
        if !(w.lo > 0.0) {
            return Cert::Over(f64::INFINITY);
        }
        reach = reach.hull(mag3([x / w, y / w, z / w]));
        let (Some(&pa), Some(&pda), Some(&pb), Some(&pdb), Some(&a4), Some(&b4)) = (
            ea.q.get(j),
            ea.dq.get(j),
            eb.q.get(j),
            eb.dq.get(j),
            ea.high.get(j),
            eb.high.get(j),
        ) else {
            return Cert::Failed(Undecided::Break);
        };
        let [x4, y4, z4, w4] = fourth_over(q, &a4.map(sa), &b4.map(sb), half);
        let e4x = Ivl::from(mag3([x4, y4, z4]).hi) * Ivl::from(h4);
        let e4w = Ivl::from(w4.mag()) * Ivl::from(h4);
        let hermite = [sa(pa), sa(add(pa, pda, h3)), sb(add(pb, pdb, -h3)), sb(pb)];
        for (s, e) in stored.iter().zip(hermite) {
            let Some(&n) = s.get(j) else {
                return Cert::Over(f64::INFINITY);
            };
            let n = shift_from(n.map(Ivl::from), world);
            least = least.min(n[3].lo);
            let [ex, ey, ez, ew] = e;
            let gx = mag3([n[0] - ex, n[1] - ey, n[2] - ez]) + e4x;
            let gw = Ivl::from((n[3] - ew).mag()) + e4w;
            dx = dx.hull(gx);
            dw = dw.hull(gw);
        }
    }
    if !(least > 0.0) {
        return Cert::Over(f64::INFINITY);
    }
    let bound = ((Ivl::from(dx.hi) + Ivl::from(reach.hi) * Ivl::from(dw.hi)) / Ivl::from(least)).hi;
    if !bound.is_finite() {
        return Cert::Over(f64::INFINITY);
    }
    if bound <= allow {
        Cert::Within(bound)
    } else {
        Cert::Over(bound)
    }
}

/// The rational form of `layout` at `tau` from homogeneous control points.
fn eval_layout(layout: Layout, ctrl: &[Hom<f64>], tau: f64) -> Option<Vec3> {
    let (pts, s) = match layout {
        Layout::TwoArcs if tau <= 0.5 => (ctrl.get(..3)?, 2.0 * tau),
        Layout::TwoArcs => (ctrl.get(2..)?, 2.0 * tau - 1.0),
        _ => (ctrl, tau),
    };
    let mut work: Vec<Hom<f64>> = pts.to_vec();
    let n = work.len();
    for level in 1..n {
        for i in 0..n - level {
            let (Some(&p), Some(&q)) = (work.get(i), work.get(i + 1)) else {
                return None;
            };
            if let Some(slot) = work.get_mut(i) {
                *slot = core::array::from_fn(|k| {
                    (1.0 - s) * p.get(k).copied().unwrap_or(f64::NAN)
                        + s * q.get(k).copied().unwrap_or(f64::NAN)
                });
            }
        }
    }
    let [x, y, z, w] = *work.first()?;
    Some(Vec3::new(x / w, y / w, z / w))
}

/// The homogeneous control points down `v` of the span's net at `s` in `[0, 1]`.
fn net_row(c: &[Vec<Hom<f64>>; 4], s: f64) -> Vec<Hom<f64>> {
    let r = 1.0 - s;
    let b = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let [c0, ..] = c;
    (0..c0.len())
        .map(|j| {
            core::array::from_fn(|k| {
                c.iter()
                    .zip(b)
                    .map(|(row, bi)| {
                        bi * row
                            .get(j)
                            .and_then(|h| h.get(k))
                            .copied()
                            .unwrap_or(f64::NAN)
                    })
                    .sum()
            })
        })
        .collect()
}

/// The largest certified bound of `spans` when each is certified, or with `open` closing
/// (whose bound is backward only, [`BlendNet::backward`]); `None` where one is not.
fn certified<'a>(spans: impl Iterator<Item = &'a SpanBound>, open: bool) -> Option<f64> {
    let mut most = 0.0_f64;
    for s in spans {
        match s.proof {
            SpanProof::Certified { bound } => most = most.max(bound),
            SpanProof::Closing { .. } if open => {}
            SpanProof::Unproven { .. } | SpanProof::Closing { .. } => return None,
        }
    }
    Some(most)
}

/// The largest distance between the net and the blend at the span's sample points.
fn sampled(blend: &Blend, layout: Layout, a: &Knot, b: &Knot, memo: &mut SectionMemo) -> f64 {
    let c = coefs(a, b);
    let mut most = 0.0_f64;
    for &s in &SAMPLE_U {
        let t = a.t + s * (b.t - a.t);
        let Ok(st) = station::solve(blend, t) else {
            return f64::INFINITY;
        };
        let Ok(exact) = section_controls(blend, layout, &st, memo) else {
            return f64::INFINITY;
        };
        let row = net_row(&c, s);
        for &tau in &SAMPLE_V {
            match (
                eval_layout(layout, &exact, tau),
                eval_layout(layout, &row, tau),
            ) {
                (Some(p), Some(q)) => most = most.max((p - q).length()),
                _ => return f64::INFINITY,
            }
        }
    }
    if most.is_nan() { f64::INFINITY } else { most }
}

// ------------------------------------------------------------------- a closing piece

/// The spans a closing piece is cut into ([`BlendNet::closed`]).
pub const CLOSE_SPANS: usize = 4;

/// The section's control points on the closing piece `c` at `t`: from its straight feet,
/// the ball about the middle of their offset points.
fn closing_controls(
    blend: &Blend,
    layout: Layout,
    c: &TangentClose,
    t: f64,
) -> Result<Vec<Hom<f64>>, NetError> {
    let no = NetError::Station(StationError::Undecided { t, residual: None });
    let f = station::feet_at(blend, t, c.at(t)).ok_or(no)?;
    let [c1, c2] = f.centres;
    let [r1, _] = f.radii;
    let feet = Feet {
        f: f.p,
        c: (c1 + c2) * 0.5,
        r: r1,
        m: f.m,
        vanishes: blend.vanishes(),
    };
    controls(layout, &feet, Vec3::new(0.0, 0.0, 0.0)).ok_or(no)
}

/// The span end at `t` on the closing piece `c`: its sections' control points, their
/// derivatives by differences along the piece (one-sided at its ends).
fn closing_knot(blend: &Blend, layout: Layout, c: &TangentClose, t: f64) -> Result<Knot, NetError> {
    let [t0, t1] = c.t();
    let q = closing_controls(blend, layout, c, t)?;
    #[allow(clippy::cast_precision_loss)]
    let step = (t1 - t0) / (4 * CLOSE_SPANS) as f64;
    let inside = |x: f64| (x - t0) * (x - t1) <= 0.0;
    let side = |dt: f64| {
        let x = t + dt;
        if inside(x) {
            closing_controls(blend, layout, c, x).ok()
        } else {
            None
        }
    };
    let diff = |a: &[Hom<f64>], b: &[Hom<f64>], h: f64| -> Vec<Hom<f64>> {
        a.iter()
            .zip(b)
            .map(|(p, q)| {
                core::array::from_fn(|i| {
                    (q.get(i).copied().unwrap_or(0.0) - p.get(i).copied().unwrap_or(0.0)) / h
                })
            })
            .collect()
    };
    let dq = match (side(-step), side(step)) {
        (Some(l), Some(h)) => diff(&l, &h, 2.0 * step),
        (None, Some(h)) => diff(&q, &h, step),
        (Some(l), None) => diff(&l, &q, step),
        (None, None) => vec![[0.0; 4]; q.len()],
    };
    let [a, b] = c.at(t);
    Ok(Knot {
        t,
        x: [a.x, a.y, b.x, b.y],
        q,
        after: Side { dq, exact: None },
        before: None,
    })
}

/// The largest distance at the sampled points between the net's span `a..b` on the
/// closing piece `c` and the piece's own sections there.
fn closing_sampled(blend: &Blend, layout: Layout, c: &TangentClose, a: &Knot, b: &Knot) -> f64 {
    let co = coefs(a, b);
    let mut most = 0.0_f64;
    for &s in &SAMPLE_U {
        let t = a.t + s * (b.t - a.t);
        let Ok(own) = closing_controls(blend, layout, c, t) else {
            return f64::INFINITY;
        };
        let row = net_row(&co, s);
        for &tau in &SAMPLE_V {
            match (
                eval_layout(layout, &own, tau),
                eval_layout(layout, &row, tau),
            ) {
                (Some(p), Some(q)) => most = most.max((p - q).length()),
                _ => return f64::INFINITY,
            }
        }
    }
    if most.is_nan() { f64::INFINITY } else { most }
}

// ------------------------------------------------------------------- the net

/// A blend's net over a run of spine parameters, with its spans' certificates (module
/// docs).
#[derive(Debug, Clone, PartialEq)]
pub struct BlendNet {
    blend: Blend,
    along: Extent1d,
    tolerance: f64,
    fit: NetFit,
    layout: Layout,
    spans: Vec<SpanBound>,
    /// The rail joints the net crosses, in order ([`Blend::to_nurbs_across`]).
    joints: Vec<NetJoint>,
    /// Whether its spans were certified or sampled ([`Blend::to_nurbs_sampled`]).
    how: How,
    net: NurbsSurface<3>,
}

/// A decided span as the net stores it: its run, its four rows of control points (the last
/// the next span's first) and its certificate.
struct Laid {
    t: [f64; 2],
    rows: [Vec<Hom<f64>>; 4],
    proof: SpanProof,
}

impl Laid {
    fn of(lo: &Knot, hi: &Knot, proof: SpanProof) -> Self {
        Self {
            t: [lo.t, hi.t],
            rows: coefs(lo, hi),
            proof,
        }
    }
}

/// A span of a net being built.
enum Piece {
    /// Kept as an earlier net stored it.
    Kept(Laid),
    /// To decide.
    Open(Box<Open>),
}

/// A span to decide: its ends and its bisections so far.
struct Open {
    lo: Knot,
    hi: Knot,
    depth: usize,
}

impl Open {
    /// The spans between neighbouring `knots`, not yet cut.
    fn between(knots: &[Knot]) -> impl Iterator<Item = Piece> + '_ {
        knots.windows(2).filter_map(|w| match w {
            [lo, hi] => Some(Piece::Open(Box::new(Self {
                lo: lo.clone(),
                hi: hi.clone(),
                depth: 0,
            }))),
            _ => None,
        })
    }
}

impl Blend {
    /// The blend's surface over `along` (spine parameters) as one rational NURBS surface,
    /// `u` the spine parameter and `v` the section's on `[0, 1]`, each span certified
    /// within its `fit`'s allowance (`tolerance` for [`NetFit::Exact`]) or
    /// [`SpanProof::Unproven`] by name (module docs). The budget is
    /// charged one unit per span certificate tried; spans past it are unproven.
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] for a run not finite or with no width, a tolerance not
    /// finite and positive, or a fit bound not finite or below the tolerance;
    /// [`NetError::ContactNeedsExact`] for a Gⁿ section with a fit other than exact; [`NetError::Station`] or [`NetError::Section`] where a span end
    /// has none; [`NetError::Net`] on overflow; [`NetError::Stopped`].
    pub fn to_nurbs(
        &self,
        along: Extent1d,
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendNet, NetError> {
        self.nurbs(along, tolerance, fit, budget, stop, How::Certified)
    }

    /// [`Blend::to_nurbs_across`] by the pin's sampled fit (`blend::fillet_solver`, its
    /// fitted face): each span's ends solved in `f64`, its sample points' distance from
    /// the exact sections checked against the allowance and the span halved while over,
    /// no certificate tried. Every span is [`SpanProof::Unproven`] with
    /// [`Undecided::Sampled`] and its sampled distance; the caller records the face as
    /// sampled (`Owed::TraceAtSeam`, research 80 `SE1j`).
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs_across`].
    pub fn to_nurbs_sampled(
        &self,
        along: Extent1d,
        joints: &[NetJoint],
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendNet, NetError> {
        self.nurbs_across(along, joints, tolerance, fit, budget, stop, How::Sampled)
    }

    fn nurbs(
        &self,
        along: Extent1d,
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
        how: How,
    ) -> Result<BlendNet, NetError> {
        check(along, tolerance, fit)?;
        if let Section::Smooth { order, .. } = self.section()
            && fit != NetFit::Exact
        {
            return Err(NetError::ContactNeedsExact { fit, order });
        }
        let mut memo = SectionMemo::new();
        let cuts = cuts(self.spine(), along);
        let mut layout = self.layout();
        if layout == Layout::Arc && wide_angle(self, &cuts) {
            layout = Layout::TwoArcs;
        }
        let knots = cuts
            .iter()
            .map(|&t| knot(self, layout, t, &mut memo, how))
            .collect::<Result<Vec<_>, _>>()?;
        let pieces = Open::between(&knots).collect();
        finish(
            self, along, tolerance, fit, layout, pieces, budget, stop, &mut memo, how,
        )
    }
}

impl Blend {
    /// The net's form down `v` before the wide-angle test.
    fn layout(&self) -> Layout {
        match self.section() {
            Section::Chord => Layout::Chord,
            Section::Circle => Layout::Arc,
            Section::Conic(rho) => Layout::Conic(rho.get() / (1.0 - rho.get())),
            Section::Smooth { order, .. } => Layout::Smooth(super::section::order_of(order)),
        }
    }

    /// [`Blend::to_nurbs`] across the rail joints `joints` its trace crossed ([`RailJoint`]):
    /// between two joints the net is the blend with each crossed support cut to the piece
    /// its stations there lie on (the piece continued past the line by its polynomial, as
    /// the rails are), so no span meets a line. At a joint the net is `C0`: the span after
    /// it starts at the span before it's last control row, which its certificate compares
    /// with its own exact section there, so the gap is held. Each span with an end within
    /// the joint's `P.t` also owes the distance between any two sections of stations
    /// across the line, on either piece or between them: the homogeneous control points of
    /// every such section are enclosed from the feet in the joint's proved box (the crossed
    /// support read through the hull of its pieces' jets), and with `dX`, `dw` their widths,
    /// `R` their reach from the box's centre and `w~` their least weight, two sections are
    /// within `(max dX_j + R max dw_j) / w~` (step 5's bound). Joints outside the run are
    /// not read; with none inside it this is [`Blend::to_nurbs`].
    ///
    /// [`RailJoint`]: super::RailJoint
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs`], and [`NetError::Joint`] where a joint's `P.t` meets
    /// the run's end, a support is not cut at a joint's line, or the sections across a
    /// joint are not enclosed.
    pub fn to_nurbs_across(
        &self,
        along: Extent1d,
        joints: &[NetJoint],
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendNet, NetError> {
        self.nurbs_across(along, joints, tolerance, fit, budget, stop, How::Certified)
    }

    #[allow(clippy::too_many_arguments)]
    fn nurbs_across(
        &self,
        along: Extent1d,
        joints: &[NetJoint],
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
        how: How,
    ) -> Result<BlendNet, NetError> {
        let Some(at) = JointsAt::of(along, joints)? else {
            return self.nurbs(along, tolerance, fit, budget, stop, how);
        };
        check(along, tolerance, fit)?;
        if let Section::Smooth { order, .. } = self.section()
            && fit != NetFit::Exact
        {
            return Err(NetError::ContactNeedsExact { fit, order });
        }
        let regions = at.regions(self, along)?;
        let mut memo = SectionMemo::new();
        let mut layout = self.layout();
        if layout == Layout::Arc
            && regions
                .iter()
                .any(|(b, r)| wide_angle(b, &cuts(b.spine(), *r)))
        {
            layout = Layout::TwoArcs;
        }
        // a sampled net proves nothing across a joint: its spans owe no spread
        let owed = match how {
            How::Certified => joints_owed(self, layout, at.all())?,
            How::Sampled => Vec::new(),
        };
        let mut done: Vec<Laid> = Vec::new();
        for (k, (b, run)) in regions.iter().enumerate() {
            let ts = cuts(b.spine(), *run);
            let mut knots = ts
                .iter()
                .map(|&t| knot(b, layout, t, &mut memo, how))
                .collect::<Result<Vec<_>, _>>()?;
            // C0 at the joint: the row before it is this run's first
            if let (
                Some(first),
                Some(Laid {
                    rows: [.., last], ..
                }),
            ) = (knots.first_mut(), done.last())
            {
                first.q.clone_from(last);
            }
            let pieces = Open::between(&knots).collect();
            let mut spans = decide(
                b, *run, tolerance, fit, layout, pieces, budget, stop, &mut memo, how,
            )?;
            for span in &mut spans {
                if let SpanProof::Certified { bound } = &mut span.proof {
                    *bound = with_owed(*bound, span.t, at.beside(k), &owed);
                }
            }
            done.extend(spans);
        }
        build(self, along, tolerance, fit, layout, &done, at.all(), how)
    }
}

/// The rail joints a run meets, by where they lie on it.
struct JointsAt {
    /// At the run's start: the run lies above it.
    start: Option<NetJoint>,
    /// Inside the run, in order.
    inside: Vec<NetJoint>,
    /// At the run's end: the run lies below it.
    end: Option<NetJoint>,
}

impl JointsAt {
    /// Those of `joints` on the run `along`; `None` where none is.
    fn of(along: Extent1d, joints: &[NetJoint]) -> Result<Option<Self>, NetError> {
        let (t0, t1) = (along.min(), along.max());
        let mut inside: Vec<NetJoint> = Vec::new();
        // a joint at the run's start or end (a closed rail starting on its support's
        // seam, unrolled: research 80, `BL45f`): the run lies on one side of its line
        let mut at_ends: [Option<NetJoint>; 2] = [None, None];
        for j in joints {
            if j.ts.hi < t0 || j.ts.lo > t1 {
                continue;
            }
            let (starts, ends) = (j.ts.lo <= t0, j.ts.hi >= t1);
            if starts != ends {
                let Some(slot) = at_ends.get_mut(usize::from(ends)) else {
                    return Err(NetError::Joint { t: j.t });
                };
                if slot.is_some() {
                    return Err(NetError::Joint { t: j.t });
                }
                *slot = Some(*j);
                continue;
            }
            if !(j.ts.lo > t0 && j.ts.hi < t1) || inside.last().is_some_and(|p| p.ts.hi >= j.ts.lo)
            {
                return Err(NetError::Joint { t: j.t });
            }
            inside.push(*j);
        }
        let clash = |e: &NetJoint| {
            inside
                .iter()
                .any(|j| j.ts.lo <= e.ts.hi && e.ts.lo <= j.ts.hi)
        };
        if at_ends.iter().flatten().any(clash) {
            let t = at_ends.iter().flatten().map(|j| j.t).next().unwrap_or(t0);
            return Err(NetError::Joint { t });
        }
        let [start, end] = at_ends;
        Ok(
            (start.is_some() || end.is_some() || !inside.is_empty()).then_some(Self {
                start,
                inside,
                end,
            }),
        )
    }

    /// Every joint, in order.
    fn all(&self) -> Vec<NetJoint> {
        self.start
            .iter()
            .chain(&self.inside)
            .chain(&self.end)
            .copied()
            .collect()
    }

    /// The joints bounding region `k`: the one below it, then the one above.
    fn beside(&self, k: usize) -> impl Iterator<Item = &NetJoint> {
        let below = k
            .checked_sub(1)
            .map_or(self.start.as_ref(), |i| self.inside.get(i));
        let above = if k == self.inside.len() {
            self.end.as_ref()
        } else {
            self.inside.get(k)
        };
        below.into_iter().chain(above)
    }

    /// The run `along` cut at the joints inside it, each region with `blend` cut below each
    /// later joint and above each earlier one, so none of its spans meets a joint's line.
    fn regions(&self, blend: &Blend, along: Extent1d) -> Result<Vec<(Blend, Extent1d)>, NetError> {
        let cut = |b: Blend, j: &NetJoint, above: bool| {
            let low = if above { !j.low_below } else { j.low_below };
            side(&b, j, low).ok_or(NetError::Joint { t: j.t })
        };
        let base = self
            .start
            .iter()
            .map(|j| (j, true))
            .chain(self.end.iter().map(|j| (j, false)))
            .try_fold(blend.clone(), |b, (j, above)| cut(b, j, above))?;
        let ends: Vec<f64> = core::iter::once(along.min())
            .chain(self.inside.iter().map(|j| j.t))
            .chain(core::iter::once(along.max()))
            .collect();
        ends.windows(2)
            .enumerate()
            .map(|(k, w)| {
                let b = self
                    .inside
                    .iter()
                    .enumerate()
                    .try_fold(base.clone(), |b, (i, j)| cut(b, j, i < k))?;
                match w {
                    [lo, hi] => Ok((b, Extent1d::new(*lo, *hi).ok_or(NetError::Refused)?)),
                    _ => Err(NetError::Refused),
                }
            })
            .collect()
    }
}

/// What a span within each of `joints`' `P.t` owes: the joint, and the spread of the sections
/// across it ([`crossing_owed`]).
fn joints_owed(
    blend: &Blend,
    layout: Layout,
    joints: Vec<NetJoint>,
) -> Result<Vec<(NetJoint, f64)>, NetError> {
    joints
        .into_iter()
        .map(|j| {
            crossing_owed(blend, layout, &j)
                .map(|o| (j, o))
                .ok_or(NetError::Joint { t: j.t })
        })
        .collect()
}

/// The certified `bound` of the span over `t` with what it owes the joints `beside` its
/// region, rounded up.
fn with_owed<'a>(
    bound: f64,
    [lo, hi]: [f64; 2],
    beside: impl Iterator<Item = &'a NetJoint>,
    owed: &[(NetJoint, f64)],
) -> f64 {
    beside
        .filter_map(|b| owed.iter().find(|(j, _)| j.t == b.t))
        .filter(|(j, _)| lo <= j.ts.hi && hi >= j.ts.lo)
        .fold(bound, |b, (_, o)| (Ivl::from(b) + Ivl::from(*o)).hi)
}

/// `j` as a net's parts claim it, its box proved again ([`Blend::rail_joint`], from the box's
/// middle) and grown to hold the one just proved. A box that holds the proof's is kept as it
/// is.
fn joint_proved(blend: &Blend, j: &NetJoint) -> Result<NetJoint, NetError> {
    let [a, b, c, d] = j.x.map(Ivl::mid);
    let seed = [Point2::new(a, b), Point2::new(c, d)];
    let no = NetError::Joint { t: j.t };
    let found = blend
        .rail_joint(j.line, j.t, seed, 1.0)
        .map_err(|_| no)?
        .net;
    // the same crossing, from the same side: the two boxes hold a common station
    let meets = |p: Ivl, q: Ivl| p.lo <= q.hi && q.lo <= p.hi;
    let same = found.low_below == j.low_below
        && meets(found.ts, j.ts)
        && found.x.into_iter().zip(j.x).all(|(p, q)| meets(p, q));
    if !same {
        return Err(no);
    }
    let mut x = j.x;
    for (x, f) in x.iter_mut().zip(found.x) {
        *x = x.hull(f);
    }
    Ok(NetJoint {
        ts: j.ts.hull(found.ts),
        x,
        ..*j
    })
}

/// `b` on the `low` side of `j`'s line ([`Blend::piece`]): `b` itself where its support
/// already ends at the line on that side (cut there by an earlier joint on the same line's
/// support), `None` where it lies wholly on the other side.
fn side(b: &Blend, j: &NetJoint, low: bool) -> Option<Blend> {
    let Surface::Nurbs(n) = b.supports().get(j.line.support)?.surface() else {
        return None;
    };
    let d = n.knot_vector(j.line.axis).domain();
    if j.line.knot >= d.max() {
        return low.then(|| b.clone());
    }
    if j.line.knot <= d.min() {
        return (!low).then(|| b.clone());
    }
    b.piece(j.line, low)
}

/// The distance between any two sections of stations across `j`'s line (on either piece
/// or between them), rounded up: [`Blend::to_nurbs_across`]'s owed term. `None` where the
/// sections are not enclosed (a Gⁿ section, read only from [`Blend::section_at`], among them).
fn crossing_owed(blend: &Blend, layout: Layout, j: &NetJoint) -> Option<f64> {
    let cf = station::crossing_feet(blend, j.line, j.ts, j.x)?;
    let feet = Feet {
        f: cf.f,
        c: cf.c,
        r: cf.r,
        m: cf.m,
        vanishes: blend.vanishes(),
    };
    let o = Vec3::new(cf.f[0].x.mid(), cf.f[0].y.mid(), cf.f[0].z.mid());
    let ctrl = controls(layout, &feet, o)?;
    let width = |x: Ivl| Ivl::from(x.hi) - Ivl::from(x.lo);
    let (mut dx, mut dw, mut reach, mut least) = (
        Ivl::from(0.0),
        Ivl::from(0.0),
        Ivl::from(0.0),
        f64::INFINITY,
    );
    for [x, y, z, w] in ctrl {
        if !(w.lo > 0.0) {
            return None;
        }
        least = least.min(w.lo);
        dx = dx.hull(mag3([width(x), width(y), width(z)]));
        dw = dw.hull(width(w));
        reach = reach.hull(mag3([x / w, y / w, z / w]));
    }
    let owed = ((Ivl::from(dx.hi) + Ivl::from(reach.hi) * Ivl::from(dw.hi)) / Ivl::from(least)).hi;
    owed.is_finite().then_some(owed)
}

fn check(along: Extent1d, tolerance: f64, fit: NetFit) -> Result<(), NetError> {
    let ok = fit.valid(tolerance)
        && along.min().is_finite()
        && along.max().is_finite()
        && along.min() < along.max()
        && tolerance.is_finite()
        && tolerance > 0.0;
    if ok { Ok(()) } else { Err(NetError::Refused) }
}

/// The first span ends: the run's ends, a NURBS spine's knots inside it and the spine's own
/// ends where the run goes on past them.
///
/// The end piece's polynomial is the spine past its domain, so no proof needs the last two.
/// They are where the round leaves its own edge and other faces start to trim it, and what
/// reads the net halves its spans: a whole span from end to end would put the trimmed ends in
/// every halving of the plain middle.
fn cuts(spine: &Curve, along: Extent1d) -> Vec<f64> {
    let (t0, t1) = (along.min(), along.max());
    let own = match spine {
        Curve::Nurbs(n) => {
            let d = n.knot_vector().domain();
            [d.min(), d.max()].map(|t| Some(t).filter(|&t| t0 < t && t < t1))
        }
        _ => [None; 2],
    };
    let [first, last] = own;
    let mut out = vec![t0];
    out.extend(first);
    out.extend(breaks::spine_knots(spine, t0, t1));
    out.extend(last);
    out.push(t1);
    out
}

/// Whether a circle's arc passes 120° at a first span end or middle.
fn wide_angle(blend: &Blend, cuts: &[f64]) -> bool {
    let mids = cuts.windows(2).filter_map(|w| match w {
        [a, b] => Some(0.5 * (a + b)),
        _ => None,
    });
    cuts.iter().copied().chain(mids).any(|t| {
        station::solve(blend, t).is_ok_and(|s| {
            let f = station_feet(blend, &s);
            if f.vanishes {
                let [m1, m2] = f.m;
                return (m1 + m2).length() / 2.0 < 0.55;
            }
            let [f1, f2] = f.f;
            let m = (f1 - f.c) + (f2 - f.c);
            sqrt(m.dot(m)) / (2.0 * f.r) < 0.55
        })
    })
}

/// Every piece decided (bisected where over the tolerance), then the net built.
#[allow(clippy::too_many_arguments)]
fn finish(
    blend: &Blend,
    along: Extent1d,
    tolerance: f64,
    fit: NetFit,
    layout: Layout,
    pieces: Vec<Piece>,
    budget: &mut Budget,
    stop: &Stop,
    memo: &mut SectionMemo,
    how: How,
) -> Result<BlendNet, NetError> {
    let done = decide(
        blend, along, tolerance, fit, layout, pieces, budget, stop, memo, how,
    )?;
    build(blend, along, tolerance, fit, layout, &done, Vec::new(), how)
}

/// Every piece decided, bisected where over the tolerance: the spans in order.
#[allow(clippy::too_many_arguments)]
fn decide(
    blend: &Blend,
    along: Extent1d,
    tolerance: f64,
    fit: NetFit,
    layout: Layout,
    pieces: Vec<Piece>,
    budget: &mut Budget,
    stop: &Stop,
    memo: &mut SectionMemo,
    how: How,
) -> Result<Vec<Laid>, NetError> {
    let mut stack: Vec<Piece> = pieces.into_iter().rev().collect();
    let mut done: Vec<Laid> = Vec::new();
    let mut out_of_budget = false;
    while let Some(p) = stack.pop() {
        stop.check()?;
        let p = match p {
            Piece::Kept(span) => {
                done.push(span);
                continue;
            }
            Piece::Open(p) => p,
        };
        let allow = fit.allowance(tolerance, along, p.lo.t, p.hi.t);
        if !out_of_budget && budget.charge(1).is_err() {
            out_of_budget = true;
        }
        if how == How::Sampled {
            // the pin's sampled fit: a span is kept where its sample points are within
            // the allowance, else halved
            let s = sampled(blend, layout, &p.lo, &p.hi, memo);
            let over = !(s <= allow) && p.depth < MAX_DEPTH;
            if over
                && bisect(
                    blend,
                    layout,
                    p.lo.clone(),
                    p.hi.clone(),
                    p.depth,
                    &mut stack,
                    memo,
                    how,
                )
                .is_ok()
            {
                continue;
            }
            done.push(Laid::of(
                &p.lo,
                &p.hi,
                SpanProof::Unproven {
                    sampled: s,
                    why: Undecided::Sampled,
                },
            ));
            continue;
        }
        let cert = if out_of_budget {
            Cert::Failed(Undecided::Budget)
        } else {
            let rows = coefs(&p.lo, &p.hi);
            certify(blend, layout, &p.lo, &p.hi, &rows, allow, memo)
        };
        let split = |why: Undecided, sampled: f64| -> bool {
            p.depth < MAX_DEPTH && why != Undecided::Budget && !(sampled <= allow)
        };
        let proof = match cert {
            Cert::Within(bound) => SpanProof::Certified { bound },
            Cert::Over(bound) => if p.depth < MAX_DEPTH {
                None
            } else {
                let s = sampled(blend, layout, &p.lo, &p.hi, memo);
                Some(SpanProof::Unproven {
                    sampled: s,
                    why: Undecided::Floor,
                })
            }
            .map_or_else(
                || {
                    let parts = parts_for(bound / allow, p.depth);
                    (parts > 2
                        && divide(
                            blend, layout, &p.lo, &p.hi, parts, p.depth, &mut stack, memo,
                        )
                        .is_some())
                    .then_some(None)
                    .or_else(|| {
                        bisect(
                            blend,
                            layout,
                            p.lo.clone(),
                            p.hi.clone(),
                            p.depth,
                            &mut stack,
                            memo,
                            how,
                        )
                        .err()
                    })
                },
                |pr| Some(Some(pr)),
            )
            .map_or(SpanProof::Certified { bound: f64::NAN }, |x| {
                x.unwrap_or(SpanProof::Certified { bound: f64::NAN })
            }),
            Cert::Failed(why) => {
                let s = sampled(blend, layout, &p.lo, &p.hi, memo);
                if split(why, s) {
                    match bisect(
                        blend,
                        layout,
                        p.lo.clone(),
                        p.hi.clone(),
                        p.depth,
                        &mut stack,
                        memo,
                        how,
                    ) {
                        Ok(()) => SpanProof::Certified { bound: f64::NAN },
                        Err(_) => SpanProof::Unproven { sampled: s, why },
                    }
                } else {
                    SpanProof::Unproven { sampled: s, why }
                }
            }
        };
        // A NaN certified bound marks a piece bisected (its halves are on the stack).
        if matches!(proof, SpanProof::Certified { bound } if bound.is_nan()) {
            continue;
        }
        done.push(Laid::of(&p.lo, &p.hi, proof));
    }
    Ok(done)
}

/// The exponent the certified bound is taken to fall by with the span's length, in
/// [`parts_for`]: the Hermite remainder alone falls as its fourth power, and the span's
/// enclosure of the fourth coefficient narrows with it too (by 7 to 8 halvings' worth on
/// the slow Gⁿ nets measured, row BL7n-cost), so a span is cut into the parts that bound
/// would ask for at this rate. Too few parts are cut again; too many leave spans finer
/// than the certificate needed.
const SPLIT_RATE: i32 = 8;

/// The most parts one over span is cut into at once, and the parts a span with no bound
/// is cut into. With the fourth coefficient bounded from the ends (row BL7n-tm) a long
/// span's bound overstates the parts its pieces need, so a cut of more than this
/// overshoots; a shallow one with no bound (its station or series not reached) is cut as
/// far ([`parts_for`]).
const SPLIT_MOST: usize = 4;

/// The parts a span over its allowance by `ratio` (its bound over the allowance) is cut
/// into at once, at depth `depth`: the least `n` with `n^SPLIT_RATE` at least `ratio`, at
/// least 2, at most [`SPLIT_MOST`] and no more than the depth left takes (each part
/// counts the halvings it stands for). An infinite or NaN ratio (no bound reached) takes
/// [`SPLIT_MOST`] in the top half of the depth and 2 below it: a deep span with no bound
/// is mostly one the net goes on to refuse, and cutting it wider only adds work there.
fn parts_for(ratio: f64, depth: usize) -> usize {
    let left = MAX_DEPTH
        .saturating_sub(depth)
        .min(usize::BITS as usize - 1);
    let most = SPLIT_MOST.min(1 << left).max(2);
    if !ratio.is_finite() || !(ratio > 1.0) {
        return if depth < MAX_DEPTH / 2 { most } else { 2 };
    }
    (2..most)
        .find(|&n| scx_num::fmath::powi(n as f64, SPLIT_RATE) >= ratio)
        .unwrap_or(most)
}

/// `lo..hi` cut into `parts` equal parts pushed, the lowest on top, each at the depth of
/// the halvings it stands for; `None` (nothing pushed) where an inner station is not
/// reached, for the caller to halve instead.
#[allow(clippy::too_many_arguments)]
fn divide(
    blend: &Blend,
    layout: Layout,
    lo: &Knot,
    hi: &Knot,
    parts: usize,
    depth: usize,
    stack: &mut Vec<Piece>,
    memo: &mut SectionMemo,
) -> Option<()> {
    let n = parts as f64;
    let mut inner = Vec::with_capacity(parts - 1);
    for i in 1..parts {
        let f = i as f64 / n;
        let t = lo.t + (hi.t - lo.t) * f;
        if !(t > lo.t && t < hi.t) || inner.last().is_some_and(|k: &Knot| !(t > k.t)) {
            return None;
        }
        inner.push(knot(blend, layout, t, memo, How::Certified).ok()?);
    }
    let deeper = depth + (parts - 1).bit_width() as usize;
    let mut ends = Vec::with_capacity(parts + 1);
    ends.push(lo.clone());
    ends.extend(inner);
    ends.push(hi.clone());
    for w in ends.windows(2).rev() {
        if let [a, b] = w {
            stack.push(Piece::Open(Box::new(Open {
                lo: a.clone(),
                hi: b.clone(),
                depth: deeper,
            })));
        }
    }
    Some(())
}

/// The halves of `lo..hi` pushed, the lower on top; where the middle has no station, the
/// span unproven at the floor.
fn bisect(
    blend: &Blend,
    layout: Layout,
    lo: Knot,
    hi: Knot,
    depth: usize,
    stack: &mut Vec<Piece>,
    memo: &mut SectionMemo,
    how: How,
) -> Result<(), Option<SpanProof>> {
    let mid = 0.5 * (lo.t + hi.t);
    if !(mid > lo.t && mid < hi.t) {
        let s = sampled(blend, layout, &lo, &hi, memo);
        return Err(Some(SpanProof::Unproven {
            sampled: s,
            why: Undecided::Floor,
        }));
    }
    let Ok(m) = knot(blend, layout, mid, memo, how) else {
        let s = sampled(blend, layout, &lo, &hi, memo);
        return Err(Some(SpanProof::Unproven {
            sampled: s,
            why: Undecided::Floor,
        }));
    };
    stack.push(Piece::Open(Box::new(Open {
        lo: m.clone(),
        hi,
        depth: depth + 1,
    })));
    stack.push(Piece::Open(Box::new(Open {
        lo,
        hi: m,
        depth: depth + 1,
    })));
    Ok(())
}

/// The net of the decided spans, in order. Every net is made here, and its run is its
/// first and last knots to the bit: a run they differ from in value is refused, the net
/// then having a surface where its run has none or the other way round.
#[allow(clippy::too_many_arguments)]
fn build(
    blend: &Blend,
    along: Extent1d,
    tolerance: f64,
    fit: NetFit,
    layout: Layout,
    done: &[Laid],
    joints: Vec<NetJoint>,
    how: How,
) -> Result<BlendNet, NetError> {
    let cols = layout.controls();
    let mut ku = Vec::new();
    let mut weighted = Vec::new();
    let mut weights = Vec::new();
    let mut spans = Vec::new();
    let refuse = |e| NetError::Net(e);
    for (i, span) in done.iter().enumerate() {
        let ([lo, hi], c) = (span.t, &span.rows);
        if !coefs_valid(c) || c.iter().any(|r| r.len() != cols) {
            return Err(NetError::Net(NurbsSurfaceError::BadWeights(
                scx_nurbs_surface::WeightCause::NotPositive {
                    row: 3 * i,
                    col: 0,
                    weight: f64::NAN,
                },
            )));
        }
        if i == 0 {
            ku.extend([lo; 4]);
        } else {
            ku.extend([lo; 3]);
        }
        let skip = usize::from(i != 0);
        for row in c.iter().skip(skip) {
            for &[x, y, z, w] in row {
                weighted.push([x, y, z]);
                weights.push(w);
            }
        }
        spans.push(SpanBound::new(lo, hi, span.proof).ok_or(NetError::Refused)?);
    }
    let first = done.first().map_or(f64::NAN, |s| s.t[0]);
    let last = done.last().map_or(f64::NAN, |s| s.t[1]);
    for (run, knot) in [(along.min(), first), (along.max(), last)] {
        if run != knot {
            return Err(NetError::Ends { run, knot });
        }
    }
    // equal in value, so this settles only a zero's sign
    let along = Extent1d::new(first, last).ok_or(NetError::Refused)?;
    ku.extend([last; 4]);
    let rows = weighted.len() / cols.max(1);
    let (pv, kv) = layout.knots();
    let ku = KnotVector::new(3, ku).map_err(|cause| {
        refuse(NurbsSurfaceError::BadKnots {
            axis: ParamAxis::U,
            cause,
        })
    })?;
    let kv = KnotVector::new(pv, kv).map_err(|cause| {
        refuse(NurbsSurfaceError::BadKnots {
            axis: ParamAxis::V,
            cause,
        })
    })?;
    let net = NurbsSurface::from_homogeneous(
        ku,
        kv,
        Net::new(rows, cols, weighted).map_err(refuse)?,
        Net::new(rows, cols, weights).map_err(refuse)?,
    )
    .map_err(refuse)?;
    Ok(BlendNet {
        blend: blend.clone(),
        along,
        tolerance,
        fit,
        layout,
        spans,
        joints,
        how,
        net,
    })
}

/// What a net's parts say of one span: its [`SpanProof`], without the bound of a certified
/// one. [`BlendNet::from_parts`] proves that span again, so its bound is always the proof's.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SpanClaim {
    /// Certified: to be proved.
    Certified,
    /// [`SpanProof::Unproven`], as it was found.
    Unproven {
        /// The largest distance found at the sampled points (not a bound).
        sampled: f64,
        /// Why it was not proved.
        why: Undecided,
    },
    /// [`SpanProof::Closing`], as it was found.
    Closing {
        /// The bound on the offset points' distance.
        gap: f64,
        /// The largest distance found at the sampled points (not a bound).
        sampled: f64,
    },
}

impl From<SpanProof> for SpanClaim {
    fn from(p: SpanProof) -> Self {
        match p {
            SpanProof::Certified { .. } => Self::Certified,
            SpanProof::Unproven { sampled, why } => Self::Unproven { sampled, why },
            SpanProof::Closing { gap, sampled } => Self::Closing { gap, sampled },
        }
    }
}

/// What a [`BlendNet`] is made of, as a record stores it. The run and the span ends are the
/// net's `u` knots; whether the spans were certified or sampled is their claims'.
#[derive(Debug, Clone)]
pub struct NetParts {
    /// The blend.
    pub blend: Blend,
    /// The tolerance asked.
    pub tolerance: f64,
    /// The fit the net was built with.
    pub fit: NetFit,
    /// The rail joints it meets, in order ([`BlendNet::joints`]).
    pub joints: Vec<NetJoint>,
    /// What is said of each span, in order.
    pub claims: Vec<SpanClaim>,
    /// The net.
    pub net: NurbsSurface<3>,
}

/// Why [`BlendNet::from_parts`] refused a net's parts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PartsCause {
    /// The net's `u` is not cubic with one knot of multiplicity 3 between two spans, clamped.
    Spans,
    /// The net's `v` is not the form the blend's section takes, or the net has no weights.
    Section,
    /// Not one claim a span.
    ProofCount,
    /// A claim's number is negative or not a number, or a closing piece's gap is infinite; or
    /// certified and sampled spans are mixed.
    Proof,
    /// The joints are out of order, overlap, lie off the run or are not at a span's end.
    Joint,
}

impl PartsCause {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Spans => "spans",
            Self::Section => "section",
            Self::ProofCount => "proof_count",
            Self::Proof => "proof",
            Self::Joint => "joint",
        }
    }
}

/// How the net was decided, read from its claims; `None` where one is not a claim a build
/// gives, or none says.
fn how_of(claims: &[SpanClaim]) -> Option<How> {
    let mut how = None;
    for c in claims {
        let this = match *c {
            SpanClaim::Certified => How::Certified,
            // a sampled distance not reached is infinite
            SpanClaim::Unproven { sampled, why } if sampled >= 0.0 => match why {
                Undecided::Sampled => How::Sampled,
                _ => How::Certified,
            },
            // a closing piece runs on from either
            SpanClaim::Closing { gap, sampled }
                if gap >= 0.0 && gap.is_finite() && sampled >= 0.0 =>
            {
                continue;
            }
            _ => return None,
        };
        if how.is_some_and(|h| h != this) {
            return None;
        }
        how = Some(this);
    }
    how
}

/// The span ends of a net's `u` knots: each once, the multiplicities [`build`] gives.
fn span_ends(ku: &[f64]) -> Option<Vec<f64>> {
    let (first, inner) = ku.split_first()?;
    let (last, inner) = inner.split_last()?;
    let ends = inner
        .chunks(3)
        .map(|c| match c {
            [a, b, c] if a == b && b == c => Some(*a),
            _ => None,
        })
        .collect::<Option<Vec<_>>>()?;
    (ends.len() >= 2
        && ends.first() == Some(first)
        && ends.last() == Some(last)
        && ends.windows(2).all(|w| matches!(w, [a, b] if a < b)))
    .then_some(ends)
}

impl BlendNet {
    /// The net of `parts`, for a record's reader: the same net, to the bit, as the one the
    /// parts were read from. Its form is checked in full, and every span claimed certified is
    /// proved against the blend by the certificate that proved it when it was built, with the
    /// same allowance; its bound is that proof's. A span claimed sampled or closing carries
    /// no proof of the net and stays what it was.
    ///
    /// Only a bound beside a rail joint may differ from the one built: the joint's box is
    /// proved again from its middle and the bound covers both boxes. The allowance limits a
    /// span's own bound, before its joints' share is added, here as in the build, so that
    /// growth never refuses a net; and the joints stay as stored, so it does not add up.
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] and [`NetError::ContactNeedsExact`] as [`Blend::to_nurbs`];
    /// [`NetError::Parts`] where the net is not one a build gives; [`NetError::NotProved`]
    /// where a certified span, or a joint beside one, is not proved.
    pub fn from_parts(parts: NetParts) -> Result<Self, NetError> {
        let NetParts {
            blend,
            tolerance,
            fit,
            joints,
            claims,
            net,
        } = parts;
        let ku = net.knot_vector(ParamAxis::U);
        let ends = span_ends(ku.knots())
            .filter(|_| ku.degree() == 3)
            .ok_or(NetError::Parts(PartsCause::Spans))?;
        let (Some(&t0), Some(&t1)) = (ends.first(), ends.last()) else {
            return Err(NetError::Parts(PartsCause::Spans));
        };
        let along = Extent1d::new(t0, t1).ok_or(NetError::Refused)?;
        check(along, tolerance, fit)?;
        if let Section::Smooth { order, .. } = blend.section()
            && fit != NetFit::Exact
        {
            return Err(NetError::ContactNeedsExact { fit, order });
        }
        let kv = net.knot_vector(ParamAxis::V);
        let is = |l: &Layout| {
            let (degree, knots) = l.knots();
            kv.degree() == degree && kv.knots() == knots
        };
        let layout = match blend.layout() {
            Layout::Arc => [Layout::Arc, Layout::TwoArcs].into_iter().find(is),
            l => Some(l).filter(is),
        }
        .filter(|_| net.is_rational())
        .ok_or(NetError::Parts(PartsCause::Section))?;
        if claims.len() + 1 != ends.len() {
            return Err(NetError::Parts(PartsCause::ProofCount));
        }
        let how = how_of(&claims).ok_or(NetError::Parts(PartsCause::Proof))?;
        // the proofs are the last part: until then a certified span's bound is not known
        let spans = ends
            .windows(2)
            .zip(claims)
            .map(|(w, claim)| {
                let proof = match claim {
                    SpanClaim::Certified => SpanProof::Certified {
                        bound: f64::INFINITY,
                    },
                    SpanClaim::Unproven { sampled, why } => SpanProof::Unproven { sampled, why },
                    SpanClaim::Closing { gap, sampled } => SpanProof::Closing { gap, sampled },
                };
                match w {
                    [a, b] => SpanBound::new(*a, *b, proof).ok_or(NetError::Refused),
                    _ => Err(NetError::Refused),
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut n = Self {
            blend,
            along,
            tolerance,
            fit,
            layout,
            spans,
            joints,
            how,
            net,
        };
        let open = n.open(along).ok_or(NetError::Parts(PartsCause::Proof))?;
        let at = JointsAt::of(open, &n.joints).map_err(|_| NetError::Parts(PartsCause::Joint))?;
        let kept = at.as_ref().map_or_else(Vec::new, JointsAt::all);
        let placed = |j: &NetJoint| ends.contains(&j.t);
        if kept != n.joints || !at.iter().flat_map(|a| &a.inside).all(placed) {
            return Err(NetError::Parts(PartsCause::Joint));
        }
        let bounds = n.proved(open, at.as_ref()).map_err(|e| match e {
            // a joint with no crossing, cut support or enclosed sections to prove it by
            NetError::Joint { t } => NetError::NotProved {
                t: [t, t],
                bound: f64::INFINITY,
            },
            e => e,
        })?;
        for (s, b) in n.spans.iter_mut().zip(bounds) {
            if let (SpanProof::Certified { bound }, Some(b)) = (&mut s.proof, b) {
                *bound = b;
            }
        }
        Ok(n)
    }

    /// The bound of each certified span, proved from the net's stored rows as its build did:
    /// region by region between the joints `at` of the run `open`, with the region's
    /// allowance and what the span owes its joints, their boxes proved again too.
    fn proved(&self, open: Extent1d, at: Option<&JointsAt>) -> Result<Vec<Option<f64>>, NetError> {
        let claimed = |p: SpanProof| matches!(p, SpanProof::Certified { .. });
        let mut out = vec![None; self.spans.len()];
        if !self.spans.iter().any(|s| claimed(s.proof)) {
            return Ok(out);
        }
        let (regions, owed) = match at {
            Some(a) => {
                let joints = a
                    .all()
                    .iter()
                    .map(|j| joint_proved(&self.blend, j))
                    .collect::<Result<_, _>>()?;
                (
                    a.regions(&self.blend, open)?,
                    joints_owed(&self.blend, self.layout, joints)?,
                )
            }
            None => (vec![(self.blend.clone(), open)], Vec::new()),
        };
        let mut memo = SectionMemo::new();
        // the region and the upper end of the span before, whose knot is the next one's lower
        let mut last: Option<(usize, Knot)> = None;
        for (slot, span) in out.iter_mut().zip(self.laid()) {
            if !claimed(span.proof) {
                continue;
            }
            let [a, b] = span.t;
            let over = |bound: f64| NetError::NotProved { t: [a, b], bound };
            let at_knot = |blend: &Blend, t: f64, memo: &mut SectionMemo| {
                knot(blend, self.layout, t, memo, How::Certified).map_err(|_| over(f64::INFINITY))
            };
            let k = regions
                .iter()
                .position(|(_, run)| run.min() <= a && b <= run.max())
                .ok_or(NetError::Parts(PartsCause::Joint))?;
            let Some((blend, run)) = regions.get(k) else {
                return Err(NetError::Parts(PartsCause::Joint));
            };
            let lo = match last.take() {
                Some((r, n)) if r == k && n.t == a => n,
                _ => at_knot(blend, a, &mut memo)?,
            };
            let hi = at_knot(blend, b, &mut memo)?;
            let allow = self.fit.allowance(self.tolerance, *run, a, b);
            let bound = match certify(blend, self.layout, &lo, &hi, &span.rows, allow, &mut memo) {
                Cert::Within(bound) => bound,
                Cert::Over(bound) => return Err(over(bound)),
                Cert::Failed(_) => return Err(over(f64::INFINITY)),
            };
            let beside = at.into_iter().flat_map(|j| j.beside(k));
            *slot = Some(with_owed(bound, span.t, beside, &owed));
            last = Some((k, hi));
        }
        Ok(out)
    }

    /// The part of the run `along` its allowance is measured over: `along` less the closing
    /// pieces an edit to it keeps at its ends. `None` where that is empty.
    fn open(&self, along: Extent1d) -> Option<Extent1d> {
        let (t0, t1) = (along.min(), along.max());
        let is_open = |s: &&SpanBound| {
            let (a, b) = (s.along.min(), s.along.max());
            let kept = t0 <= a && b <= t1 && matches!(s.proof, SpanProof::Closing { .. });
            a < t1 && t0 < b && !kept
        };
        let lo = if t0 < self.along.min() {
            t0
        } else {
            self.spans.iter().find(is_open)?.along.min().max(t0)
        };
        let hi = if t1 > self.along.max() {
            t1
        } else {
            self.spans.iter().rev().find(is_open)?.along.max().min(t1)
        };
        Extent1d::new(lo, hi)
    }

    /// The blend.
    #[must_use]
    pub const fn blend(&self) -> &Blend {
        &self.blend
    }

    /// The run of spine parameters.
    #[must_use]
    pub const fn along(&self) -> Extent1d {
        self.along
    }

    /// The tolerance asked.
    #[must_use]
    pub const fn tolerance(&self) -> f64 {
        self.tolerance
    }

    /// The fit the net was built with.
    #[must_use]
    pub const fn fit(&self) -> NetFit {
        self.fit
    }

    /// The net.
    #[must_use]
    pub const fn net(&self) -> &NurbsSurface<3> {
        &self.net
    }

    /// The spans in order, each with its certificate.
    #[must_use]
    pub fn spans(&self) -> &[SpanBound] {
        &self.spans
    }

    /// The rail joints the net meets, in order, one at an end of its run included: each cuts
    /// the support its spans beside it are read from ([`Blend::to_nurbs_across`]).
    #[must_use]
    pub fn joints(&self) -> &[NetJoint] {
        &self.joints
    }

    /// The spans in order as stored, read from the net's rows.
    fn laid(&self) -> impl Iterator<Item = Laid> + '_ {
        let cols = self.layout.controls();
        // every net is built from its homogeneous points
        let (wp, w) = match (self.net.weighted_points(), self.net.weights()) {
            (Some(wp), Some(w)) => (wp.points(), w.points()),
            _ => (&[][..], &[][..]),
        };
        let row = move |i: usize| -> Vec<Hom<f64>> {
            wp.iter()
                .zip(w)
                .skip(i * cols)
                .take(cols)
                .map(|(&[x, y, z], &w)| [x, y, z, w])
                .collect()
        };
        self.spans.iter().enumerate().map(move |(i, s)| Laid {
            t: [s.along.min(), s.along.max()],
            rows: core::array::from_fn(|k| row(3 * i + k)),
            proof: s.proof,
        })
    }

    /// The largest certified bound when every span is certified; `None` where one is not,
    /// a closing piece's included ([`BlendNet::backward`] bounds that only backward).
    #[must_use]
    pub fn bound(&self) -> Option<f64> {
        certified(self.spans.iter(), false)
    }

    /// The largest certified bound over the spans before the closing pieces: `Some` where
    /// every span is certified or closing.
    #[must_use]
    pub fn bound_open(&self) -> Option<f64> {
        certified(self.spans.iter(), true)
    }

    /// [`Self::bound`] (with `open`, [`Self::bound_open`]) over the spans that meet `over`
    /// alone: the part of the net a face keeps where the net runs on past the face's ends,
    /// only so the face's cut there lies on it (row `PF1008`). A span that only touches
    /// `over` at an end is left out.
    #[must_use]
    pub fn bound_over(&self, over: Extent1d, open: bool) -> Option<f64> {
        let meets = |s: &&SpanBound| s.along.min() < over.max() && s.along.max() > over.min();
        certified(self.spans.iter().filter(meets), open)
    }

    /// Over the closing pieces ([`SpanProof::Closing`]), the largest backward bound: how far
    /// their balls stand from tangent to both supports, half the offset points' gap. `None`
    /// where the net has no closing piece.
    #[must_use]
    pub fn backward(&self) -> Option<f64> {
        self.spans
            .iter()
            .filter_map(|s| match s.proof {
                SpanProof::Closing { gap, .. } => Some(0.5 * gap),
                _ => None,
            })
            .reduce(f64::max)
    }

    /// Where the net stands far out ([`FAR_REACH`] times its extent from the origin) and
    /// every span is certified or stopped at the bisection floor ([`Undecided::Floor`]), at
    /// least one: the largest of the certified bounds and the floor spans' sampled
    /// distances. Not a bound (row `MR1z`): far out the knots' station boxes carry the
    /// world's rounding, which the floor cannot halve, so the caller records it as sampled
    /// (`Owed::FarNetSpan`). `None` in place, or where any span stopped for another cause.
    #[must_use]
    pub fn far_sampled(&self) -> Option<f64> {
        let mut most = 0.0_f64;
        let mut floor = false;
        for s in &self.spans {
            match s.proof {
                SpanProof::Certified { bound } => most = most.max(bound),
                SpanProof::Unproven {
                    sampled,
                    why: Undecided::Floor,
                } if sampled.is_finite() => {
                    floor = true;
                    most = most.max(sampled);
                }
                _ => return None,
            }
        }
        (floor && self.is_far()).then_some(most)
    }

    /// In place, over the spans that meet `over` ([`Self::bound_over`]; with `open`, a closing
    /// piece left out): where every span is certified or stopped at the bisection floor
    /// ([`Undecided::Floor`]) with a finite sampled distance within `tol`, the net's fit
    /// tolerance, at least one of them, the largest of the certified bounds and the floor
    /// spans' sampled distances. Not a bound: the caller records it as sampled
    /// (`Owed::NetSpanFloor`, the pin's `gn_certify_span_reusing`, which samples the span). A
    /// net far out is [`Self::far_sampled`]'s; `None` there, and where any span stopped for
    /// another cause or sampled past `tol`.
    #[must_use]
    pub fn floor_sampled_over(&self, over: Extent1d, open: bool, tol: f64) -> Option<f64> {
        if self.is_far() {
            return None;
        }
        let meets = |s: &&SpanBound| s.along.min() < over.max() && s.along.max() > over.min();
        let mut most = 0.0_f64;
        let mut floor = false;
        for s in self.spans.iter().filter(meets) {
            match s.proof {
                SpanProof::Certified { bound } => most = most.max(bound),
                SpanProof::Closing { .. } if open => {}
                SpanProof::Unproven {
                    sampled,
                    why: Undecided::Floor,
                } if sampled.is_finite() && sampled <= tol => {
                    floor = true;
                    most = most.max(sampled);
                }
                _ => return None,
            }
        }
        floor.then_some(most)
    }

    /// Where the net was built by the pin's sampled fit ([`Blend::to_nurbs_sampled`]): the
    /// largest of its spans' sampled distances. Not a bound; the caller records it as
    /// sampled (`Owed::TraceAtSeam`). `None` for a certified net.
    #[must_use]
    pub fn sampled(&self) -> Option<f64> {
        (self.how == How::Sampled).then(|| {
            self.spans
                .iter()
                .map(|s| match s.proof {
                    SpanProof::Unproven { sampled, .. } | SpanProof::Closing { sampled, .. } => {
                        sampled
                    }
                    SpanProof::Certified { bound } => bound,
                })
                .fold(
                    0.0_f64,
                    |m, x| if x.is_nan() { f64::INFINITY } else { m.max(x) },
                )
        })
    }

    /// Whether the net's control points stand more than [`FAR_REACH`] times their extent
    /// from the origin: where their world coordinates round at a size the net's own does
    /// not explain.
    fn is_far(&self) -> bool {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in self.net.points().points() {
            for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
                *l = l.min(*x);
                *h = h.max(*x);
            }
        }
        let extent = lo.iter().zip(&hi).fold(0.0_f64, |m, (l, h)| m.max(h - l));
        let reach = lo.iter().chain(&hi).fold(0.0_f64, |m, x| m.max(x.abs()));
        extent.is_finite() && extent > 0.0 && reach.is_finite() && reach > FAR_REACH * extent
    }

    /// The first unproven span's cause, `None` when every span is certified.
    #[must_use]
    pub fn undecided(&self) -> Option<Undecided> {
        self.spans.iter().find_map(|s| match s.proof {
            SpanProof::Unproven { why, .. } => Some(why),
            SpanProof::Certified { .. } | SpanProof::Closing { .. } => None,
        })
    }

    /// The net run on over the closing pieces `closes` ([`Blend::tangent_close`]), each
    /// beginning where the net ends (or ending where it begins): every piece cut into
    /// [`CLOSE_SPANS`] spans, their sections built from the piece's straight feet
    /// ([`SpanProof::Closing`], research 80 `BL52d`).
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] where the net crosses rail joints, or a piece does not begin at
    /// an end of the net or runs back over it, or is too short to cut; [`NetError::Station`] where a piece's feet have no section; those of the
    /// net's build.
    pub fn closed(&self, closes: &[TangentClose]) -> Result<Self, NetError> {
        let (t0, t1) = (self.along.min(), self.along.max());
        if self.joints.iter().any(|j| j.ts.lo > t0 && j.ts.hi < t1) {
            // a joined net's runs are each a cut blend (research 80 `BL45e`): not run on
            return Err(NetError::Refused);
        }
        let mut done: Vec<Laid> = self.laid().collect();
        let mut memo = SectionMemo::new();
        let mut along = self.along;
        for c in closes {
            let [t0, t1] = c.t();
            let (first, last) = (along.min(), along.max());
            let at_end = t0 == last && t1 > last;
            let at_start = t0 == first && t1 < first;
            if !(at_end || at_start) {
                return Err(NetError::Refused);
            }
            let mut from = knot(&self.blend, self.layout, t0, &mut memo, self.how)?;
            // the piece starts on the row the net stores
            let row = if at_end {
                done.last().map(|s| &s.rows[3])
            } else {
                done.first().map(|s| &s.rows[0])
            };
            from.q.clone_from(row.ok_or(NetError::Refused)?);
            let mut ks = vec![from];
            let mut before = t0;
            for i in 1..=CLOSE_SPANS {
                // the last is the piece's own end, which the sum can round off
                let t = if i == CLOSE_SPANS {
                    t1
                } else {
                    #[allow(clippy::cast_precision_loss)]
                    let s = i as f64 / CLOSE_SPANS as f64;
                    t0 + s * (t1 - t0)
                };
                if !(if at_end { t > before } else { t < before }) {
                    return Err(NetError::Refused);
                }
                before = t;
                ks.push(closing_knot(&self.blend, self.layout, c, t)?);
            }
            let mut spans: Vec<Laid> = ks
                .windows(2)
                .filter_map(|w| match w {
                    [a, b] => {
                        let sampled = closing_sampled(&self.blend, self.layout, c, a, b);
                        let proof = SpanProof::Closing {
                            gap: c.gap(),
                            sampled,
                        };
                        Some(if at_end {
                            Laid::of(a, b, proof)
                        } else {
                            Laid::of(b, a, proof)
                        })
                    }
                    _ => None,
                })
                .collect();
            if at_end {
                done.append(&mut spans);
                along = Extent1d::new(first, t1).ok_or(NetError::Refused)?;
            } else {
                spans.reverse();
                spans.append(&mut done);
                done = spans;
                along = Extent1d::new(t1, last).ok_or(NetError::Refused)?;
            }
        }
        build(
            &self.blend,
            along,
            self.tolerance,
            self.fit,
            self.layout,
            &done,
            self.joints.clone(),
            self.how,
        )
    }

    /// The net of the same blend over `along`: the spans inside it kept with their
    /// certificates, the spans its ends cut or add certified.
    /// A net across rail joints is built afresh over `along` ([`Blend::to_nurbs_across`]).
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs`].
    pub fn edited(
        &self,
        along: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NetError> {
        if !self.joints.is_empty() {
            // a joined net's runs are each a cut blend: built afresh over the new run
            return self.blend.nurbs_across(
                along,
                &self.joints,
                self.tolerance,
                self.fit,
                budget,
                stop,
                self.how,
            );
        }
        check(along, self.tolerance, self.fit)?;
        let open = self.open(along).unwrap_or(along);
        let (t0, t1) = (along.min(), along.max());
        let blend = &self.blend;
        let mut memo = SectionMemo::new();
        let mut pieces = Vec::new();
        let (first, last) = (self.along.min(), self.along.max());
        // new spans below the old run, cut at the spine's knots
        let fresh = |lo: f64, hi: f64, pieces: &mut Vec<Piece>, memo: &mut SectionMemo| {
            let ext = Extent1d::new(lo, hi).ok_or(NetError::Refused)?;
            let ks = cuts(blend.spine(), ext)
                .into_iter()
                .map(|t| knot(blend, self.layout, t, memo, self.how))
                .collect::<Result<Vec<_>, _>>()?;
            pieces.extend(Open::between(&ks));
            Ok::<(), NetError>(())
        };
        if t0 < first {
            fresh(t0, first.min(t1), &mut pieces, &mut memo)?;
        }
        for span in self.laid() {
            let [a, b] = span.t;
            if b <= t0 || a >= t1 {
                continue;
            }
            // a tapered allowance moves with the run, so a kept bound must still fit it
            let holds = match span.proof {
                SpanProof::Certified { bound } => {
                    bound <= self.fit.allowance(self.tolerance, open, a, b)
                }
                SpanProof::Unproven { .. } | SpanProof::Closing { .. } => true,
            };
            if a >= t0 && b <= t1 && holds {
                pieces.push(Piece::Kept(span));
            } else {
                let mut lo = knot(blend, self.layout, a.max(t0), &mut memo, self.how)?;
                let mut hi = knot(blend, self.layout, b.min(t1), &mut memo, self.how)?;
                // an end the net stores keeps its row, which the neighbour's certificate reads
                let [first, .., last] = span.rows;
                if a >= t0 {
                    lo.q = first;
                }
                if b <= t1 {
                    hi.q = last;
                }
                pieces.push(Piece::Open(Box::new(Open { lo, hi, depth: 0 })));
            }
        }
        if t1 > last {
            fresh(last.max(t0), t1, &mut pieces, &mut memo)?;
        }
        let done = decide(
            blend,
            open,
            self.tolerance,
            self.fit,
            self.layout,
            pieces,
            budget,
            stop,
            &mut memo,
            self.how,
        )?;
        build(
            blend,
            along,
            self.tolerance,
            self.fit,
            self.layout,
            &done,
            Vec::new(),
            self.how,
        )
    }
}

#[cfg(test)]
pub(super) mod tests;
