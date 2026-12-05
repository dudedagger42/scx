// Written for solidcorex. Apache-2.0.
//! A surface continued past one side of its parameter box by a parameter step, exactly, in a
//! requested continuity: the constructions of the pin's `Surface::extended_by_distance`
//! (`surface/extend.rs`, its `Local`), without the distance solve.
//!
//! [`SideRows::of`] reads the surface's net seen from the side: rows of homogeneous points
//! `(w P, w)` along the extended direction, the side at their high end (a low side read on
//! the surface [`NurbsSurface::reversed`]: negation is exact). [`SideRows::grown`] then
//! continues every row past the side by the parameter step `e`:
//!
//! - [`ExactContinuity::Natural`]: the boundary span's polynomial continued, on the
//!   homogeneous rows: [`NurbsSurface::extended`], the one continuation in scx.
//! - [`ExactContinuity::Tangent`]: the boundary piece mirrored. The extension at `b + s` is
//!   `L C(b - s)`, `L` the linear map of `R^4` that fixes the hyperplane through the end
//!   point lifted from the Euclidean mirror plane (normal to the row's last leg) and reverses
//!   the row's homogeneous end derivative. On a polynomial row it is the Euclidean mirror; on
//!   every row the homogeneous surface is C1 across the side. A row whose last leg is no
//!   longer than its rounding (a pole) is mirrored through its end point, `2 P_n - C(b -
//!   s)`. A step longer than the rows' parameter range mirrors in steps, each mirroring the
//!   last, at most [`MAX_MIRROR_STEPS`]. The mirror is made in each row's local frame
//!   (translated by its end point), so its rounding is that of the rows' extent, not of the
//!   part's distance from the origin.
//! - [`ExactContinuity::Curvature`]: the Tangent construction mirroring at most the last
//!   span a step, the extension's second row solved from the C2 condition on the homogeneous
//!   rows: the surface is curvature continuous across the side.
//! - [`ExactContinuity::Ruled`]: each row continued by the homogeneous line `H_n + s D`, `D =
//!   (p / h) (rho H_n - H_(n-1))` with one `rho` for every row (the rows' largest end weight
//!   ratio `w_(n-1) / w_n`, 1 on a polynomial net), written as one span of degree `p` by
//!   degree elevation of the line. The surface is straight along `s` and C1 across the side.
//!   Where the end weight ratios differ the rows' lengths saturate (a bounded reach); past it
//!   [`SideRows::ruled_product`] builds the ruled surface `S + s S_u` itself in the
//!   homogeneous form `(H W + s (H_u W - H W_u), W^2)`, of degree `2 q` across the side, the
//!   source written in that form too ([`SideExtension::source`]).
//!
//! The source's net and knots are kept bit for bit (but in the product form): the end knot
//! stays at multiplicity `p` as the joint and the extension's spans follow it. A step shorter
//! than the side's knot can carry ([`SideRows::least_step`]) is refused. A result whose
//! weights are not all positive is [`Growth::WeightNotPositive`]; one whose net overflowed, or
//! whose knots the pin's knot fixup would merge or spread, is [`Growth::Unproved`].
//!
//! Each construction carries a certified bound on how far its points are from the exact
//! construction's ([`SideExtension::extension`]): the pin's for the mirrors and the line;
//! for Natural the running bound of [`NurbsSurface::extended_bounded`] (the pin's
//! `Local::natural` bounds its own de Casteljau continuation in each row's local frame; scx's
//! one continuation is bounded in the part's frame).
//!
//! | solidcore at the pin (`surface/extend.rs`) | here |
//! |---|---|
//! | `Continuity` | [`ExactContinuity`] |
//! | `Local`, `Local::of` | [`SideRows`], [`SideRows::of`] (the side turned to the high end of u) |
//! | `Local::extended` | [`SideRows::grown`] |
//! | `Local::least_step` | [`SideRows::least_step`] |
//! | `Local::has_product_form`, `ruled_product`, `product_source_bound` | [`SideRows::has_product_form`], [`SideRows::ruled_product`] |
//! | `Local::natural` | [`NurbsSurface::extended_bounded`], its homogeneous bound made 3D as [`SideExtension::extension`] |
//! | `Local::mirrored_by`, `mirrored`, `mirror`, `reflection` | private, the same names |
//! | `Local::ruled`, `exact_leg` | private, the same names |
//! | the solve (`solve`, `extended_by_distance`) | not here: `scx_surface`'s distance solve |
//!
//! Deviations: the product form is allowed up to scx's [`MAX_DEGREE`] (the pin's is 17); the
//! sliver refusal names the extension parameter it reached as a parameter (the pin names it as
//! a distance, `docs/12` `extend-sliver-names-parameter`).

use scx_num::certified::gamma;
use scx_num::eft::fma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::EFF_ZERO_PARAM;
use scx_num::tol::scaled_zero;
use scx_nurbs::bezier::product_matrix;
use scx_nurbs::{KnotVector, MAX_DEGREE, NurbsCurve, NurbsError};

use crate::{Boundary, ExtendCause, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// A homogeneous point `(w x, w y, w z, w)`.
type H = [f64; 4];

/// The pin's `MAX_STEPS`: a budget on one Tangent or Curvature extension's mirror steps, a
/// limit on its size, not on any convergence (about `log2(e / range) + 1` steps for Tangent,
/// `ceil(e / h)` for Curvature).
pub const MAX_MIRROR_STEPS: usize = 4096;

/// The pin's `LEAST_STEP_TRIES`: growth steps of [`SideRows::least_step`] (each closes the
/// rounding shortfall; two do).
const LEAST_STEP_TRIES: usize = 8;

/// The pin's `EXACT_PRODUCT_FLOOR`: the smallest product magnitude whose fused remainder
/// ([`exact_leg`]) is a normal number.
const EXACT_PRODUCT_FLOOR: f64 = f64::MIN_POSITIVE / (f64::EPSILON * f64::EPSILON);

/// An index a valid surface's rows or knots have is missing.
const MISSING: NurbsSurfaceError = NurbsSurfaceError::Defect {
    why: "an index of a valid surface's knots or net is missing",
};

/// How a surface continues past its side (the pin's `surface::extend::Continuity`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ExactContinuity {
    /// The surface itself, continued: its boundary span's polynomial.
    Natural,
    /// Tangent continuous: the boundary piece mirrored.
    Tangent,
    /// Curvature continuous: the mirror with its second row from the C2 condition.
    Curvature,
    /// Tangent continuous and ruled: each row continued by a homogeneous line along its end
    /// tangent, a span of degree `p` by degree elevation of the line.
    Ruled,
}

/// A surface grown past a side ([`SideRows::grown`]).
#[derive(Debug, Clone, PartialEq)]
pub struct SideExtension {
    /// The surface: the source's parameters, over a box grown past the side.
    pub surface: NurbsSurface<3>,
    /// A certified bound on the 3D distance of the part past the side from the
    /// construction's definition (the continued polynomial, the mirror, the C2 row, the
    /// line), from the rounding of making its net.
    pub extension: f64,
    /// A certified bound on the 3D distance of the result over the source's box from the
    /// source: 0 (its net and knots there are the source's, bit for bit) but for the Ruled
    /// product form, which writes the source of degree `2 q` across the side.
    pub source: f64,
}

/// What a step past a side gives ([`SideRows::grown`]).
#[derive(Debug, Clone, PartialEq)]
pub enum Growth {
    /// The surface grown.
    Grown(Box<SideExtension>),
    /// A weight of the result is not positive: its denominator may vanish past the side.
    WeightNotPositive,
    /// The result's net overflowed, or its knots would not survive the knot fixup at the
    /// pin's merge scale (a span that rounds away): no extension to measure.
    Unproved,
}

/// A surface's net seen from one side ([`SideRows::of`]): the source of every continuation
/// past it.
#[derive(Debug, Clone)]
pub struct SideRows {
    surface: NurbsSurface<3>,
    side: Boundary,
    local: Local,
}

impl SideRows {
    /// The rows of `surface` at `side`.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Extension`]: [`ExtendCause::NetTooSmall`] for a degree 0 along
    /// the side's direction or rows of no more points than the degree;
    /// [`ExtendCause::NotClamped`] where the side's end knot is not `p + 1` times.
    pub fn of(surface: &NurbsSurface<3>, side: Boundary) -> Result<Self> {
        let fail = |cause| NurbsSurfaceError::Extension { side, cause };
        let high = to_high(surface, side);
        let (u, v) = (
            high.knot_vector(ParamAxis::U),
            high.knot_vector(ParamAxis::V),
        );
        let (nu, nv) = (high.points().nrows(), high.points().ncols());
        let h = |i: usize, j: usize| -> Result<H> {
            Ok(
                if let (Some(wp), Some(w)) = (high.weighted_points(), high.weights()) {
                    let p = wp.get(i, j).ok_or(MISSING)?;
                    [p[0], p[1], p[2], *w.get(i, j).ok_or(MISSING)?]
                } else {
                    let p = high.points().get(i, j).ok_or(MISSING)?;
                    [p[0], p[1], p[2], 1.0]
                },
            )
        };
        let rows = (0..nv)
            .map(|j| (0..nu).map(|i| h(i, j)).collect::<Result<Vec<H>>>())
            .collect::<Result<Vec<_>>>()?;
        let local = Local {
            rows,
            knots: u.knots().to_vec(),
            p: u.degree(),
            rational: high.is_rational(),
            err: 0.0,
            err_w: 0.0,
            q: v.degree(),
            frame: None,
            across: v.knots().to_vec(),
        };
        if local.p == 0 || local.rows.iter().any(|r| r.len() <= local.p) {
            return Err(fail(ExtendCause::NetTooSmall));
        }
        // clamped at the side: the end knot p + 1 times
        let b = local.end()?;
        if !local.knots.iter().rev().take(local.p + 1).all(|&x| x == b) {
            return Err(fail(ExtendCause::NotClamped));
        }
        Ok(Self {
            surface: surface.clone(),
            side,
            local,
        })
    }

    /// The side.
    #[must_use]
    pub const fn side(&self) -> Boundary {
        self.side
    }

    /// The parameter of the side on the surface.
    ///
    /// # Errors
    ///
    /// None for rows [`Self::of`] made (a defect otherwise).
    pub fn end(&self) -> Result<f64> {
        let b = self.local.end()?;
        Ok(if is_high(self.side) { b } else { -b })
    }

    /// The parameter range of the rows' direction.
    ///
    /// # Errors
    ///
    /// None for rows [`Self::of`] made (a defect otherwise).
    pub fn range(&self) -> Result<f64> {
        self.local.range()
    }

    /// The shortest step the side's end knot `b` can carry (its last span `[c, b]`): every
    /// continuity's new end knot is `b + e`, and it must survive the pin's knot fixup at
    /// [`EFF_ZERO_PARAM`] (a knot nearer its neighbour than the ends' scaled zero is merged
    /// onto it, a span shorter than `EFF_ZERO_PARAM` spread). The span `fl(b + e) - b` is at
    /// least both, and `e` at least `(b - c) EPSILON`, so the continuation's parameter `1 + e
    /// / (b - c)` is past 1. A distance solve asks nothing shorter.
    ///
    /// # Errors
    ///
    /// A defect where the knots are not finite or the step does not settle in
    /// [`LEAST_STEP_TRIES`] growths (two do).
    pub fn least_step(&self) -> Result<f64> {
        self.local.least_step()
    }

    /// Whether Ruled has a form past the rows' reach ([`Self::ruled_product`]): the rows'
    /// end weight ratios differ past rounding (equal ratios reach any distance) and the
    /// product form has a B-spline (clamped across the side, of degree `2 q` at most
    /// [`MAX_DEGREE`]).
    #[must_use]
    pub fn has_product_form(&self) -> bool {
        self.local.has_product_form()
    }

    /// The surface grown past the side by the parameter step `e` in the continuity `how`
    /// (module docs).
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Extension`]: [`ExtendCause::NotPositive`] for an `e` that is not
    /// finite and positive; [`ExtendCause::BelowLeastStep`] for one shorter than
    /// [`Self::least_step`]; [`ExtendCause::TooDeep`] past [`MAX_MIRROR_STEPS`];
    /// [`ExtendCause::Sliver`] where a mirror step would leave a remainder shorter than a
    /// least step and the ask cannot be split around it, naming the step reached.
    /// [`NurbsSurfaceError::Edit`] where a row's knot insertion is refused.
    pub fn grown(&self, how: ExactContinuity, e: f64) -> Result<Growth> {
        let fail = |cause| NurbsSurfaceError::Extension {
            side: self.side,
            cause,
        };
        if !(e.is_finite() && e > 0.0) {
            return Err(fail(ExtendCause::NotPositive { step: e }));
        }
        // a new end knot the knot fixup merges onto the side's or spreads, whatever the
        // continuity
        let least = self.least_step()?;
        if e < least {
            return Err(fail(ExtendCause::BelowLeastStep { step: e, least }));
        }
        let grown = match how {
            ExactContinuity::Natural => return self.natural(e),
            ExactContinuity::Ruled => self.local.ruled(e)?,
            ExactContinuity::Tangent | ExactContinuity::Curvature => self
                .local
                .mirrored_by(how == ExactContinuity::Curvature, e)
                .map_err(|r| self.cause(r))?,
        };
        self.finish(&grown, 0.0)
    }

    /// Ruled past the reach of rows whose end weight ratios differ (module docs): the ruled
    /// surface `S + s S_u` past the side, of degree `2 q` across it, and the source written
    /// in that form ([`SideExtension::source`] its rounding). The caller checks
    /// [`Self::has_product_form`] first.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Extension`] with [`ExtendCause::AcrossNotClamped`] where the
    /// knots across the side are not clamped; a defect where the net has fewer than two
    /// points along the side's direction or is of degree 0 across it.
    pub fn ruled_product(&self, e: f64) -> Result<Growth> {
        let source = self
            .local
            .product_source_bound()
            .map_err(|e| self.cause(e))?;
        let grown = self.local.ruled_product(e).map_err(|e| self.cause(e))?;
        self.finish(&grown, source)
    }

    /// Natural: [`NurbsSurface::extended_bounded`] to the side's end moved by `e`, its
    /// homogeneous bound made a 3D one ([`homogeneous_bound`]).
    fn natural(&self, e: f64) -> Result<Growth> {
        let d = self.surface.domain();
        let (mut u, mut v) = (d.x_interval(), d.y_interval());
        let grow = |x: Extent1d| match self.side {
            Boundary::UMin | Boundary::VMin => Extent1d::new(x.min() - e, x.max()),
            Boundary::UMax | Boundary::VMax => Extent1d::new(x.min(), x.max() + e),
        };
        match self.side {
            Boundary::UMin | Boundary::UMax => u = grow(u).ok_or(MISSING)?,
            Boundary::VMin | Boundary::VMax => v = grow(v).ok_or(MISSING)?,
        }
        let (surface, err) = match self
            .surface
            .extended_bounded(Extent2d::from_intervals(u, v))
        {
            Ok(s) => s,
            Err(NurbsSurfaceError::Edit {
                cause: NurbsError::Weight { .. },
                ..
            }) => return Ok(Growth::WeightNotPositive),
            Err(NurbsSurfaceError::Edit {
                cause: NurbsError::PointNotFinite { .. },
                ..
            }) => return Ok(Growth::Unproved),
            Err(e) => return Err(e),
        };
        let kept = [ParamAxis::U, ParamAxis::V]
            .iter()
            .all(|&a| knot_fixup_preserves(surface.knot_vector(a).knots()));
        Ok(if kept {
            let extension = homogeneous_bound(&surface, err);
            Growth::Grown(Box::new(SideExtension {
                surface,
                extension,
                source: 0.0,
            }))
        } else {
            Growth::Unproved
        })
    }

    /// The rows grown, as a surface: refused weights, then an overflowed net or knots the
    /// fixup would change (the pin's `made`).
    fn finish(&self, grown: &Local, source: f64) -> Result<Growth> {
        if !grown.is_positive() {
            return Ok(Growth::WeightNotPositive);
        }
        if !grown.is_finite() {
            return Ok(Growth::Unproved);
        }
        let extension = grown.bound();
        if !knot_fixup_preserves(&grown.knots) || !knot_fixup_preserves(&grown.across) {
            return Ok(Growth::Unproved);
        }
        let surface = from_high(&grown.surface()?, self.side);
        Ok(Growth::Grown(Box::new(SideExtension {
            surface,
            extension,
            source,
        })))
    }

    /// A construction's refusal named for this side.
    fn cause(&self, e: Refusal) -> NurbsSurfaceError {
        e.at(self.side)
    }
}

/// Why a construction stopped, before its side is known.
enum Refusal {
    Cause(ExtendCause),
    Edit(NurbsError),
    Other(NurbsSurfaceError),
}

impl Refusal {
    /// The refusal named for `side`.
    fn at(self, side: Boundary) -> NurbsSurfaceError {
        match self {
            Self::Cause(cause) => NurbsSurfaceError::Extension { side, cause },
            Self::Edit(cause) => NurbsSurfaceError::Edit {
                axis: side_axis(side),
                cause,
            },
            Self::Other(e) => e,
        }
    }
}

impl From<NurbsSurfaceError> for Refusal {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Other(e)
    }
}

impl From<NurbsError> for Refusal {
    fn from(e: NurbsError) -> Self {
        Self::Edit(e)
    }
}

type Made<T> = core::result::Result<T, Refusal>;

/// The direction a side is extended along.
const fn side_axis(side: Boundary) -> ParamAxis {
    match side {
        Boundary::UMin | Boundary::UMax => ParamAxis::U,
        Boundary::VMin | Boundary::VMax => ParamAxis::V,
    }
}

const fn is_high(side: Boundary) -> bool {
    matches!(side, Boundary::UMax | Boundary::VMax)
}

/// The surface turned so that `side` is `u = u_max` (exact: negation and transposition).
fn to_high(s: &NurbsSurface<3>, side: Boundary) -> NurbsSurface<3> {
    match side {
        Boundary::UMax => s.clone(),
        Boundary::UMin => s.reversed(ParamAxis::U),
        Boundary::VMax => s.swapped(),
        Boundary::VMin => s.swapped().reversed(ParamAxis::U),
    }
}

/// [`to_high`] undone.
fn from_high(s: &NurbsSurface<3>, side: Boundary) -> NurbsSurface<3> {
    match side {
        Boundary::UMax => s.clone(),
        Boundary::UMin => s.reversed(ParamAxis::U),
        Boundary::VMax => s.swapped(),
        Boundary::VMin => s.reversed(ParamAxis::U).swapped(),
    }
}

fn lin(a: f64, x: H, b: f64, y: H) -> H {
    [
        a * x[0] + b * y[0],
        a * x[1] + b * y[1],
        a * x[2] + b * y[2],
        a * x[3] + b * y[3],
    ]
}

fn sub(x: H, y: H) -> H {
    lin(1.0, x, -1.0, y)
}

fn dot4(x: H, y: H) -> f64 {
    x[0] * y[0] + x[1] * y[1] + x[2] * y[2] + x[3] * y[3]
}

fn largest(x: &H) -> f64 {
    x.iter().fold(0.0_f64, |m, c| m.max(c.abs()))
}

/// Whether [`lin`]`(a, x, -1, y)`'s coordinate `fl(fl(a x) - y)` is `a x - y` exactly: the
/// product exact (its fused remainder 0, the product past [`EXACT_PRODUCT_FLOOR`] or `a` or `x`
/// zero) and the difference exact, by Sterbenz's lemma (`y / 2 <= a x <= 2 y`, of one sign) or
/// a zero operand. Equal end weights give `a` 1 and a difference of exactly 0.
fn exact_leg(a: f64, x: f64, y: f64) -> bool {
    let ax = a * x;
    let product_exact = if ax == 0.0 {
        a == 0.0 || x == 0.0
    } else {
        ax.is_finite() && ax.abs() >= EXACT_PRODUCT_FLOOR && fma(a, x, -ax) == 0.0
    };
    product_exact
        && (ax == 0.0
            || y == 0.0
            || (ax.is_sign_negative() == y.is_sign_negative()
                && ax.abs() <= 2.0 * y.abs()
                && y.abs() <= 2.0 * ax.abs()))
}

/// The rows at the high end of u (the pin's `Local`).
#[derive(Debug, Clone)]
struct Local {
    /// One row per column of the net (v index), of homogeneous points along u.
    rows: Vec<Vec<H>>,
    knots: Vec<f64>,
    p: usize,
    rational: bool,
    /// A bound on how far each extension point's homogeneous coordinates are from the exact
    /// construction's (0 for the source's own points, kept bit for bit).
    err: f64,
    /// A bound on how far each extension point's weight is from the exact construction's: 0
    /// on a polynomial net (its weights are exactly 1 whatever the rows' fourth coordinate
    /// rounded to); on a rational one [`Self::err`] where a construction does not bound the
    /// weights alone.
    err_w: f64,
    /// The degree across the rows.
    q: usize,
    /// The 3D bound of a construction made in a local frame, which [`Self::bound`] returns
    /// in place of the one from [`Self::err`].
    frame: Option<f64>,
    /// The knots across the rows, of degree [`Self::q`].
    across: Vec<f64>,
}

impl Local {
    fn end(&self) -> Result<f64> {
        self.knots.last().copied().ok_or(MISSING)
    }

    fn start(&self) -> Result<f64> {
        self.knots.first().copied().ok_or(MISSING)
    }

    fn range(&self) -> Result<f64> {
        Ok(self.end()? - self.start()?)
    }

    /// [`SideRows::least_step`].
    fn least_step(&self) -> Result<f64> {
        let a = self.start()?;
        let b = self.end()?;
        let c = self.before_end(0)?;
        if !(a.is_finite() && b.is_finite() && b > c) {
            return Err(MISSING);
        }
        let mut e = EFF_ZERO_PARAM.max((b - c) * f64::EPSILON);
        for _ in 0..LEAST_STEP_TRIES {
            let end = b + e;
            let span = end - b;
            // the fixup's own tests, on the knots as they will be (the ends' scaled zero
            // is even in sign, so a low side's negated knots give the same)
            let need = merge_scale(a, end);
            if span >= need && 1.0 + e / (b - c) > 1.0 {
                return Ok(e);
            }
            // short by rounding (or by the end's own scaled zero): grow by the shortfall,
            // and at least by the rounding of `b + e`
            e += (need - span).max(end.abs() * f64::EPSILON);
        }
        Err(MISSING)
    }

    /// The point a mirror step of `e` reflects the end at, and whether it was moved: `b - e`,
    /// not before the start, and moved onto a knot of the piece when it lies within the knot
    /// fixup's merge scale ([`merge_scale`], at the new end `2 b - refl`) of one without being
    /// on it. A reflection beside a knot would leave a span of that scale between the knot's
    /// image and the new end, which the fixup merges; on the knot the mirror adds none.
    fn reflection(&self, e: f64) -> Result<(f64, bool)> {
        let a = self.start()?;
        let b = self.end()?;
        let refl = (b - e).max(a);
        let need = merge_scale(a, 2.0 * b - refl);
        // the knots are sorted: the nearest below `refl` and the first at or past it
        let at = self.knots.partition_point(|&x| x < refl);
        if self.knots.get(at) == Some(&refl) {
            return Ok((refl, false));
        }
        let below = at.checked_sub(1).and_then(|i| self.knots.get(i)).copied();
        let above = self.knots.get(at).copied().filter(|&x| x < b);
        let near = [below, above]
            .into_iter()
            .flatten()
            .filter(|&x| (x - refl).abs() < need)
            .min_by(|&x, &y| (x - refl).abs().total_cmp(&(y - refl).abs()));
        Ok(near.map_or((refl, false), |x| (x, true)))
    }

    /// The knot `back` places before the end's `p + 1` copies (`u_n` for 0).
    fn before_end(&self, back: usize) -> Result<f64> {
        self.knots
            .iter()
            .rev()
            .nth(self.p + 1 + back)
            .copied()
            .ok_or(MISSING)
    }

    /// As a surface with the side at `u = u_max`.
    fn surface(&self) -> Result<NurbsSurface<3>> {
        let nu = self.rows.first().map_or(0, Vec::len);
        let nv = self.rows.len();
        let at = |i: usize, j: usize| -> Result<H> {
            self.rows
                .get(j)
                .and_then(|r| r.get(i))
                .copied()
                .ok_or(MISSING)
        };
        let mut points = Vec::with_capacity(nu * nv);
        for i in 0..nu {
            for j in 0..nv {
                points.push(at(i, j)?);
            }
        }
        let u = KnotVector::new(self.p, self.knots.clone()).map_err(|cause| {
            NurbsSurfaceError::Edit {
                axis: ParamAxis::U,
                cause,
            }
        })?;
        let v = KnotVector::new(self.q, self.across.clone()).map_err(|cause| {
            NurbsSurfaceError::Edit {
                axis: ParamAxis::V,
                cause,
            }
        })?;
        let xyz = |x: &H| [x[0], x[1], x[2]];
        if self.rational {
            let weighted = Net::new(nu, nv, points.iter().map(xyz).collect())?;
            let weights = Net::new(nu, nv, points.iter().map(|x| x[3]).collect())?;
            NurbsSurface::from_homogeneous(u, v, weighted, weights)
        } else {
            NurbsSurface::new(
                u,
                v,
                Net::new(nu, nv, points.iter().map(xyz).collect())?,
                None,
            )
        }
    }

    /// The rows with `t` inserted until it has multiplicity `p`, from a copy (knot insertion:
    /// exact for the curve, to rounding for its points).
    fn with_knot(&self, t: f64) -> Made<Self> {
        let mult = self.knots.iter().filter(|&&x| x == t).count();
        if mult >= self.p {
            return Ok(self.clone());
        }
        let kv = KnotVector::new(self.p, self.knots.clone())?;
        let mut rows = Vec::with_capacity(self.rows.len());
        let mut knots = self.knots.clone();
        for r in &self.rows {
            let c =
                NurbsCurve::<4>::new(kv.clone(), r.clone(), None)?.insert_knot(t, self.p - mult)?;
            knots = c.knots().to_vec();
            rows.push(c.points().to_vec());
        }
        // each inserted point a convex combination of two, `p - mult` times over: the
        // points' rounding, gamma_(3 (p - mult)) of the largest coordinate, on top of theirs
        let err = self.err + gamma(3 * (self.p - mult)) * self.size();
        // the weights the same way, of the largest weight
        let err_w = if self.rational {
            self.err_w + gamma(3 * (self.p - mult)) * self.weight_size()
        } else {
            0.0
        };
        Ok(Self {
            rows,
            knots,
            err,
            err_w,
            frame: None,
            ..self.clone()
        })
    }

    /// Whether every coordinate is finite.
    fn is_finite(&self) -> bool {
        self.rows.iter().flatten().flatten().all(|x| x.is_finite())
    }

    /// The largest weight (0 on a polynomial net).
    fn weight_size(&self) -> f64 {
        if !self.rational {
            return 0.0;
        }
        self.rows
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x[3].abs()))
    }

    /// The largest homogeneous coordinate.
    fn size(&self) -> f64 {
        self.rows
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(largest(x)))
    }

    /// A bound on the 3D distance of the surface of these rows from the exact construction's,
    /// from the homogeneous bounds [`Self::err`] and [`Self::err_w`]: `S = sum N H / sum N
    /// w`, so a change of at most `err` in each point coordinate and `err_w` in each weight
    /// moves it at most `(sqrt 3 err + |S| err_w) / w_min` (a polynomial net's weights are
    /// exactly 1: `sqrt 3 err`).
    fn bound(&self) -> f64 {
        if let Some(b) = self.frame {
            return b;
        }
        if self.err == 0.0 && self.err_w == 0.0 {
            return 0.0;
        }
        let (mut wmin, mut pmax) = (f64::INFINITY, 0.0_f64);
        for x in self.rows.iter().flatten() {
            let w = if self.rational { x[3] } else { 1.0 };
            wmin = wmin.min(w);
            pmax = pmax.max((x[0].abs() + x[1].abs() + x[2].abs()) / w.abs());
        }
        let err_w = if self.rational { self.err_w } else { 0.0 };
        // the rounding of this bound itself, a few ulps
        (2.0 * self.err + pmax * err_w) / wmin * (1.0 + gamma(8))
    }

    /// The rounding of the Ruled product form ([`Self::ruled_product`]), relative to the
    /// product's size: `2 gamma_(6 i) + gamma_(q + 6)`, from the `i` insertions of the Bezier
    /// cut, a convex combination each, then the Bernstein product's sum of at most `q + 1`
    /// terms, its coefficient of exact integers rounding three times, each term twice more.
    fn product_rounding(&self) -> Made<f64> {
        let inserted: usize = interior_knots(&self.across, self.q)?
            .iter()
            .map(|&(_, mult)| self.q.saturating_sub(mult))
            .sum();
        Ok(2.0 * gamma(6 * inserted) + gamma(self.q + 6))
    }

    /// Whether every weight is positive.
    fn is_positive(&self) -> bool {
        !self.rational
            || self
                .rows
                .iter()
                .flatten()
                .all(|x| x[3] > 0.0 && x[3].is_finite())
    }

    /// [`SideRows::has_product_form`].
    fn has_product_form(&self) -> bool {
        if !self.rational || self.q == 0 || 2 * self.q > MAX_DEGREE {
            return false;
        }
        let ratios = || self.rows.iter().map(|r| end_ratio(r).unwrap_or(f64::NAN));
        let rho = ratios().fold(f64::NEG_INFINITY, f64::max);
        let least = ratios().fold(f64::INFINITY, f64::min);
        rho - least > gamma(4) * rho.abs() && interior_knots(&self.across, self.q).is_ok()
    }

    /// [`SideExtension::source`] of the Ruled product form: `err (sqrt 3 + |S|) / w_min`
    /// as [`Self::bound`], the form's weights at least the least weight times the least end
    /// weight (Bezier points are convex combinations of net points, and a product's Bernstein
    /// coefficients convex combinations of its factors' products).
    fn product_source_bound(&self) -> Made<f64> {
        let a = self.product_rounding()?;
        // each coordinate of a product is at most `s w`, `s` the largest of `H`, `w` of `W`
        let w = self
            .rows
            .iter()
            .filter_map(|r| r.last())
            .fold(0.0_f64, |m, x| m.max(x[3].abs()));
        let m = self.size() * w;
        let (mut wmin, mut pmax) = (f64::INFINITY, 0.0_f64);
        for x in self.rows.iter().flatten() {
            wmin = wmin.min(x[3]);
            pmax = pmax.max((x[0].abs() + x[1].abs() + x[2].abs()) / x[3].abs());
        }
        let wend = self
            .rows
            .iter()
            .filter_map(|r| r.last())
            .fold(f64::INFINITY, |m, x| m.min(x[3]));
        Ok(a * m * (2.0 + pmax) / (wmin * wend) * (1.0 + gamma(8)))
    }

    /// The source's rows and knots, the end knot down to multiplicity `p` as the joint, then
    /// the extension's points `ext[j]` (after the joint point) and knots `knots` (after the
    /// joint).
    fn joined(&self, ext: Vec<Vec<H>>, knots: &[f64]) -> Result<Self> {
        let keep = self.knots.len().checked_sub(1).ok_or(MISSING)?;
        let mut all: Vec<f64> = self.knots.iter().take(keep).copied().collect();
        all.extend_from_slice(knots);
        let rows = self
            .rows
            .iter()
            .zip(ext)
            .map(|(r, x)| r.iter().copied().chain(x).collect())
            .collect();
        Ok(Self {
            rows,
            knots: all,
            frame: None,
            ..self.clone()
        })
    }

    /// Each row's origin: its end point (any point would do: it is exact by choice), for a
    /// construction made in a local frame. The weights are positive (a surface's are).
    fn row_origins(&self) -> Result<Vec<[f64; 3]>> {
        self.rows
            .iter()
            .map(|r| {
                let x = r.last().ok_or(MISSING)?;
                let w = if self.rational { x[3] } else { 1.0 };
                Ok([x[0] / w, x[1] / w, x[2] / w])
            })
            .collect()
    }

    /// Tangent (`curvature` false) or Curvature past the side by `e`: mirror steps, each
    /// mirroring at most the last piece, made in the rows' local frame. Each row is
    /// translated by its own origin ([`Self::row_origins`], `H' = H - w O_j`, weights
    /// unchanged), so the mirror's rounding, its gain and the C2 row's are relative to the
    /// rows' local size; the translations round once each, the way back not amplified. The
    /// source's rows are kept as they are, and the 3D bound is that of the local construction
    /// ([`Self::frame`]).
    fn mirrored_by(&self, curvature: bool, e: f64) -> Made<Self> {
        let origins = self.row_origins()?;
        let mut local = self.clone();
        let mut moved = 0.0_f64;
        for (r, o) in local.rows.iter_mut().zip(&origins) {
            for x in r.iter_mut() {
                let w = x[3];
                for (v, &oc) in x.iter_mut().zip(o) {
                    // the difference rounds by one ulp of its result; the product `w O` too,
                    // unless the weight is exactly 1 (a polynomial net)
                    *v -= w * oc;
                    let product = if self.rational { (w * oc).abs() } else { 0.0 };
                    moved = moved.max(v.abs() + product);
                }
            }
        }
        local.err = self.err + gamma(2) * moved;
        let mut cur = local;
        let mut left = e;
        let mut steps = 0;
        while left > 0.0 {
            steps += 1;
            if steps > MAX_MIRROR_STEPS {
                return Err(Refusal::Cause(ExtendCause::TooDeep));
            }
            // Curvature mirrors at most the last Bezier span a step, so its C2 point is
            // that span's end and the extension is continuous in e; Tangent mirrors the
            // whole piece (a prefix family in e either way)
            let most = if curvature {
                cur.end()? - cur.before_end(0)?
            } else {
                cur.range()?
            };
            let least = cur.least_step()?;
            let b = cur.end()?;
            let wanted = left.min(most);
            // a reflection beside a knot is put on it (`reflection`): the step is then the
            // distance to that knot
            let (mut refl, snapped) = cur.reflection(wanted)?;
            let mut step = if snapped { b - refl } else { wanted };
            // what is left of the ask must be nothing or at least a least step: a shorter
            // remainder would be a sliver span the knot fixup merges or spreads. The ask is
            // split in two instead, the remainder two least steps, or refused naming the
            // step reached so far: never a short surface
            let sliver = |step: f64| left - step > 0.0 && left - step < least;
            if sliver(step) {
                let (r, _) = cur.reflection(left - 2.0 * least)?;
                let first = b - r;
                if left < 3.0 * least || first < least || sliver(first) {
                    return Err(Refusal::Cause(ExtendCause::Sliver {
                        reached: e - left + step,
                    }));
                }
                (refl, step) = (r, first);
            }
            cur = cur.mirrored(refl, curvature)?;
            left -= step;
        }
        // the extension's points back in the part's frame, after the source's rows as they are
        let (mut wmin, mut pmax, mut back) = (f64::INFINITY, 0.0_f64, 0.0_f64);
        for x in cur.rows.iter().flatten() {
            let w = if self.rational { x[3] } else { 1.0 };
            wmin = wmin.min(w);
            pmax = pmax.max((x[0].abs() + x[1].abs() + x[2].abs()) / w.abs());
        }
        let mut rows = Vec::with_capacity(self.rows.len());
        for ((src, grown), o) in self.rows.iter().zip(&cur.rows).zip(&origins) {
            let mut row = src.clone();
            for x in grown.get(src.len()..).ok_or(MISSING)? {
                let mut x = *x;
                let w = x[3];
                for (v, &oc) in x.iter_mut().zip(o) {
                    back = back.max(v.abs() + (w * oc).abs());
                    *v += w * oc;
                }
                row.push(x);
            }
            rows.push(row);
        }
        let diam = origin_diameter(&origins, self.q);
        let mut out = cur;
        out.rows = rows;
        out.frame = Some(frame_bound(out.err, out.err_w, pmax + diam, back, wmin));
        Ok(out)
    }

    /// Ruled: each row continued by the homogeneous line `H_n + s D`, with
    /// `D = (p / h) (rho H_n - H_(n-1))` and one `rho`, the rows' largest `w_(n-1) / w_n`,
    /// written by degree elevation over `[b, b + e]`: the points `H_n + (i e / h) (rho H_n - H_(n-1))`. Its
    /// bound: the points' rounding, each coordinate's from that coordinate's terms (the
    /// weight's too, alone), and where a leg coordinate `rho H_n - H_(n-1)` is computed
    /// exactly ([`exact_leg`]), from that leg as computed.
    fn ruled(&self, e: f64) -> Result<Self> {
        let b = self.end()?;
        let h = b - self.before_end(0)?;
        let p = self.p;
        #[allow(clippy::cast_precision_loss)]
        let pf = p as f64;
        let c = e / h;
        let mut ends = Vec::with_capacity(self.rows.len());
        for row in &self.rows {
            let mut back = row.iter().rev();
            let (Some(&pn), Some(&pn1)) = (back.next(), back.next()) else {
                return Err(MISSING);
            };
            ends.push((pn, pn1));
        }
        // one rho for every row (any one keeps the surface C1); the largest keeps every
        // weight at least its row's end weight: w_n (1 + (i e / h) (rho - rho_j))
        let rho = if self.rational {
            ends.iter()
                .fold(f64::NEG_INFINITY, |m, (pn, pn1)| m.max(pn1[3] / pn[3]))
        } else {
            1.0
        };
        let (mut err, mut err_w, mut ext) = (0.0_f64, 0.0_f64, Vec::with_capacity(ends.len()));
        for (pn, pn1) in ends {
            let leg = lin(rho, pn, -1.0, pn1);
            let q: Vec<H> = (1..=p)
                .map(|i| {
                    #[allow(clippy::cast_precision_loss)]
                    let t = c * i as f64;
                    lin(1.0, pn, t, leg)
                })
                .collect();
            // rounding, coordinate by coordinate: the leg (a product and a difference), t
            // (two products) and the point (a product and a sum), gamma_6 of that
            // coordinate's terms; a leg coordinate computed exactly carries no rounding of
            // its own, so its size is the computed one
            let coordinate = |((pj, p1j), lj): ((&f64, &f64), &f64)| {
                let leg_size = if exact_leg(rho, *pj, *p1j) {
                    lj.abs()
                } else {
                    rho.abs() * pj.abs() + p1j.abs()
                };
                gamma(6) * (pj.abs() + c * pf * leg_size)
            };
            let coordinates = || pn.iter().zip(pn1.iter()).zip(leg.iter());
            err = coordinates().fold(err, |m, x| m.max(coordinate(x)));
            // the weight coordinate the same way, of the weights alone
            err_w = coordinates()
                .next_back()
                .map_or(err_w, |x| err_w.max(coordinate(x)));
            ext.push(q);
        }
        let knots = vec![b + e; p + 1];
        let mut out = self.joined(ext, &knots)?;
        out.err = self.err.max(err);
        out.err_w = if self.rational {
            self.err_w.max(err_w)
        } else {
            0.0
        };
        Ok(out)
    }

    /// Ruled past the reach of rows whose end weight ratios differ: the ruled surface `S + s
    /// S_u` past the joint, in the homogeneous form `(H W + s (H_u W - H W_u), W^2)`, and the
    /// source written in that form, its homogeneous points times `W`. The curves across are
    /// cut into Bezier pieces and multiplied piece by piece, so the result is of degree `2 q`
    /// across. The weights past the joint are the joint's, bit for bit.
    ///
    /// Its bound: with `a` of [`Self::product_rounding`] and `m = s w` (`s` the largest
    /// homogeneous coordinate, `w` the largest weight of the last two columns), the joint's
    /// `H W` is within `a m`, and `|H_u|`, `|W_u|` are at most `2 p / h` of `s`, `w`, so `X2 =
    /// H_u W - H W_u` is at most `4 p m / h` within `a + gamma_4` of that; the point `X1 + (i
    /// e / p) X2` adds `gamma_4`.
    fn ruled_product(&self, e: f64) -> Made<Self> {
        let b = self.end()?;
        let h = b - self.before_end(0)?;
        let (p, q) = (self.p, self.q);
        #[allow(clippy::cast_precision_loss)]
        let pf = p as f64;
        let n = self.rows.first().map_or(0, Vec::len);
        if n < 2 || q == 0 {
            return Err(MISSING.into());
        }
        let joints = interior_knots(&self.across, q)?;
        let column = |i: usize| -> Result<Vec<H>> {
            self.rows
                .iter()
                .map(|r| r.get(i).copied().ok_or(MISSING))
                .collect()
        };
        let end = column(n - 1)?;
        let before = column(n - 2)?;
        let derivative: Vec<H> = end
            .iter()
            .zip(&before)
            .map(|(x, y)| lin(pf / h, *x, -pf / h, *y))
            .collect();
        let hu = bezier_pieces(&derivative, &self.across, q)?;
        let end = bezier_pieces(&end, &self.across, q)?;
        let w: Vec<f64> = end.iter().map(|x| x[3]).collect();
        let wu: Vec<f64> = hu.iter().map(|x| x[3]).collect();
        let pm = product_matrix(q, q)?;
        let written = (0..n)
            .map(|i| times(&bezier_pieces(&column(i)?, &self.across, q)?, &w, &pm, q))
            .collect::<Made<Vec<Vec<H>>>>()?;
        // past the joint: X1 + s X2, X1 = H W (the last column), X2 = H_u W - H W_u, whose
        // weight is exactly 0
        let x1 = written.last().ok_or(MISSING)?;
        let x2 = times(&hu, &w, &pm, q)?
            .iter()
            .zip(&times(&end, &wu, &pm, q)?)
            .map(|(x, y)| {
                let d = sub(*x, *y);
                [d[0], d[1], d[2], 0.0]
            })
            .collect::<Vec<H>>();
        let ext: Vec<Vec<H>> = x1
            .iter()
            .zip(&x2)
            .map(|(x, y)| {
                (1..=p)
                    .map(|i| {
                        #[allow(clippy::cast_precision_loss)]
                        let t = e * i as f64 / pf;
                        lin(1.0, *x, t, *y)
                    })
                    .collect()
            })
            .collect();
        let rows = (0..x1.len())
            .map(|j| {
                written
                    .iter()
                    .map(|c| c.get(j).copied().ok_or(MISSING))
                    .collect::<Result<Vec<H>>>()
            })
            .collect::<Result<Vec<Vec<H>>>>()?;
        let a = self.product_rounding()? + gamma(8);
        let wmax = self
            .rows
            .iter()
            .flat_map(|r| r.iter().rev().take(2))
            .fold(0.0_f64, |m, x| m.max(x[3].abs()));
        let m = self.size() * wmax;
        let form = Self {
            rows,
            knots: self.knots.clone(),
            p,
            rational: true,
            err: 0.0,
            err_w: 0.0,
            q: 2 * q,
            frame: None,
            across: product_knots(&self.across, &joints, q)?,
        };
        let mut out = form.joined(ext, &vec![b + e; p + 1])?;
        out.err = self.err * wmax + a * m * (1.0 + 4.0 * pf * e / h);
        // the bound holds every homogeneous coordinate, the weights' included
        out.err_w = out.err;
        Ok(out)
    }

    /// One mirror step reflecting the end at `refl` (from [`Self::reflection`], `a <= refl <
    /// b`): the piece over `[refl, b]` (from a copy with `refl` at multiplicity `p`) mapped by
    /// each row's `L` and reversed; for Curvature its second row then from the C2 condition.
    /// The new end knot is `2 b - refl`.
    fn mirrored(&self, refl: f64, curvature: bool) -> Made<Self> {
        let b = self.end()?;
        let a = self.start()?;
        let p = self.p;
        let piece_src = if refl > a {
            self.with_knot(refl)?
        } else {
            self.clone()
        };
        let inner: Vec<f64> = self
            .knots
            .iter()
            .copied()
            .filter(|&x| x > refl && x < b)
            .collect();
        let len = inner.len() + p + 1;
        // the extension's knots after the joint: the inner knots mirrored, then the new end
        let mut knots: Vec<f64> = inner.iter().rev().map(|&x| 2.0 * b - x).collect();
        knots.extend(core::iter::repeat_n(2.0 * b - refl, p + 1));
        let mut ext = Vec::with_capacity(self.rows.len());
        let mut err = 0.0_f64;
        for (row, src) in self.rows.iter().zip(&piece_src.rows) {
            let (Some(&pn), Some(&pn1)) = (row.last(), row.iter().rev().nth(1)) else {
                return Err(MISSING.into());
            };
            let (map, amp, round) = mirror(pn, pn1);
            // the piece read from b backwards, without the joint point; the first after it
            // on the last leg's line, so its image is exactly `2 pn - x` (L fixes pn and
            // reverses the leg): the tangent across the joint carries no rounding of L
            let mut q = Vec::with_capacity(len);
            for (i, x) in src.iter().rev().take(len).skip(1).enumerate() {
                let m = largest(x);
                if i == 0 {
                    q.push(lin(2.0, pn, -1.0, *x));
                    err = err.max(piece_src.err + gamma(2) * (2.0 * largest(&pn) + m));
                } else {
                    q.push(map(*x));
                    err = err.max(amp * piece_src.err + round * m);
                }
            }
            ext.push(q);
        }
        if curvature && p >= 2 {
            // the C2 condition across the joint on the homogeneous rows
            let h1 = b - self.before_end(0)?;
            let h2 = b - self.before_end(1)?;
            let (Some(&v1), Some(&v2)) = (knots.first(), knots.get(1)) else {
                return Err(MISSING.into());
            };
            let (g1, g2) = (v1 - b, v2 - b);
            for (row, q) in self.rows.iter().zip(ext.iter_mut()) {
                let mut back = row.iter().rev();
                let (Some(&pn), Some(&pn1), Some(&pn2)) = (back.next(), back.next(), back.next())
                else {
                    return Err(MISSING.into());
                };
                let Some(&q1) = q.first() else {
                    return Err(MISSING.into());
                };
                // Q2 = Q1 + g2 [(g1 / h1) ((Pn - Pn1) / h1 - (Pn1 - Pn2) / h2) + (Q1 - Pn) / g1]
                let second = lin(1.0 / h1, sub(pn, pn1), -1.0 / h2, sub(pn1, pn2));
                let step = lin(g1 / h1, second, 1.0 / g1, sub(q1, pn));
                if let Some(q2) = q.get_mut(1) {
                    *q2 = lin(1.0, q1, g2, step);
                }
                // its rounding: gamma_12 of its terms' magnitudes, and q1's and the rows'
                // errors carried by the formula's coefficients
                let m = [pn, pn1, pn2, q1]
                    .iter()
                    .fold(0.0_f64, |m, x| m.max(largest(x)));
                let gain = 1.0 + g2 * (2.0 * g1 / h1 * (1.0 / h1 + 1.0 / h2) + 2.0 / g1);
                err = err.max(gain * (err + self.err) + gamma(12) * gain * m);
            }
        }
        let mut out = self.joined(ext, &knots)?;
        out.err = self.err.max(err);
        // the mirror's map mixes the weight into the points: its weights bounded by `err`
        out.err_w = if self.rational { out.err } else { 0.0 };
        Ok(out)
    }
}

/// The 3D bound of a surface whose homogeneous control coordinates are each within `err` of
/// the exact construction's, the weights too (as [`Local::bound`]): `S = sum N H / sum N w`
/// moves at most `(sqrt 3 err + |S| err) / w_min`, `|S|` at most the largest l1 size of a
/// control point; a polynomial surface's weights are exactly 1.
fn homogeneous_bound(s: &NurbsSurface<3>, err: f64) -> f64 {
    if err == 0.0 {
        return 0.0;
    }
    let pmax = s
        .points()
        .points()
        .iter()
        .fold(0.0_f64, |m, p| m.max(p[0].abs() + p[1].abs() + p[2].abs()));
    match s.weights() {
        None => 2.0 * err * (1.0 + gamma(8)),
        Some(w) => {
            let wmin = w.points().iter().fold(f64::INFINITY, |m, &x| m.min(x));
            (2.0 * err + pmax * err) / wmin * (1.0 + gamma(8))
        }
    }
}

/// Rows of different origins mix at a point: the `q + 1` rows of a span across, so the
/// largest l1 distance between two origins within `q + 1` consecutive rows.
fn origin_diameter(origins: &[[f64; 3]], q: usize) -> f64 {
    let mut diam = 0.0_f64;
    for (i, oi) in origins.iter().enumerate() {
        for oj in origins.iter().skip(i + 1).take(q) {
            let dist = (oi[0] - oj[0]).abs() + (oi[1] - oj[1]).abs() + (oi[2] - oj[2]).abs();
            diam = diam.max(dist);
        }
    }
    diam
}

/// The 3D bound of a construction made in a local frame: `S = sum N (H' + w O_j) / sum N w`,
/// an error of at most `err` in each local point coordinate and `err_w` in each weight moves
/// it at most `sqrt 3 err + |S - O_j| err_w`, with `|S - O_j| <= reach` for every row `j` at
/// the point; the way back's rounding `gamma_2 back` in each coordinate moves it at most
/// `sqrt 3` of that; all over the least weight `wmin`.
fn frame_bound(err: f64, err_w: f64, reach: f64, back: f64, wmin: f64) -> f64 {
    ((2.0 * err + reach * err_w) * (1.0 + gamma(4)) + 2.0 * gamma(2) * back) / wmin
        * (1.0 + gamma(8))
}

/// The map of the mirror at a row's end `pn` with the point `pn1` before it: the linear map
/// of `R^4` fixing the hyperplane `n . x = 0`, with `n = (w_n nu, -H_n . nu)` and
/// `nu = w_(n-1) H_n - w_n H_(n-1)`, and reversing `D = pn - pn1`: `x - 2 D (n . x) / (n . D)`,
/// with `n . D = nu . nu`. A leg no longer than its rounding leaves no tangent: the point
/// reflection `2 pn - x` there. Also how much the map can grow an error, and its rounding per unit of the
/// point's largest coordinate.
fn mirror(pn: H, pn1: H) -> (impl Fn(H) -> H, f64, f64) {
    let (wn, w1) = (pn[3], pn1[3]);
    let nu = [
        w1 * pn[0] - wn * pn1[0],
        w1 * pn[1] - wn * pn1[1],
        w1 * pn[2] - wn * pn1[2],
    ];
    let tangent = nu
        .iter()
        .zip(pn.iter().zip(&pn1))
        .any(|(x, (a, b))| x.abs() > gamma(3) * ((w1 * a).abs() + (wn * b).abs()));
    let nd = nu[0] * nu[0] + nu[1] * nu[1] + nu[2] * nu[2];
    let n: H = [
        wn * nu[0],
        wn * nu[1],
        wn * nu[2],
        -(pn[0] * nu[0] + pn[1] * nu[1] + pn[2] * nu[2]),
    ];
    let d = sub(pn, pn1);
    let reflect = tangent && nd > 0.0;
    // how much L can grow an error (`1 + 2 |D| |n|_1 / nd` in the largest coordinate), and
    // its rounding per unit of the point's largest coordinate: the map's own (a 4-term dot,
    // a division, a product and a difference) and that of n and nd, gamma_12 of the gain
    let (amp, round) = if reflect {
        let n1: f64 = n.iter().map(|c| c.abs()).sum();
        let gain = 1.0 + 2.0 * largest(&d) * n1 / nd;
        (gain, gamma(12) * gain)
    } else {
        (1.0, gamma(2) * 3.0)
    };
    let map = move |x: H| {
        if reflect {
            lin(1.0, x, -2.0 * dot4(n, x) / nd, d)
        } else {
            lin(2.0, pn, -1.0, x)
        }
    };
    (map, amp, round)
}

/// The scale below which the pin's knot fixup merges two knots of a vector from `a` to
/// `end` (or spreads a span): the ends' scaled zero, at least [`EFF_ZERO_PARAM`].
fn merge_scale(a: f64, end: f64) -> f64 {
    EFF_ZERO_PARAM.max(scaled_zero([a, end]))
}

/// Whether every distinct span survives both of the pin's knot fixup passes at the scale of
/// the final ends.
fn knot_fixup_preserves(knots: &[f64]) -> bool {
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return false;
    };
    let scale = merge_scale(first, last);
    knots.iter().all(|knot| knot.is_finite())
        && knots
            .windows(2)
            .all(|pair| matches!(pair, [a, b] if a.to_bits() == b.to_bits() || b - a >= scale))
}

/// The row's `w_(n-1) / w_n`.
fn end_ratio(row: &[H]) -> Option<f64> {
    let mut back = row.iter().rev();
    let (pn, pn1) = (back.next()?, back.next()?);
    Some(pn1[3] / pn[3])
}

/// The distinct interior knots of `knots` with their multiplicities, for the curves across
/// cut into continuous Bezier pieces of degree `q`: refused unless clamped at both ends (an
/// interior knot is at most `q` times in any knot vector of a surface).
fn interior_knots(knots: &[f64], q: usize) -> Made<Vec<(f64, usize)>> {
    let (Some(&lo), Some(&hi)) = (knots.first(), knots.last()) else {
        return Err(MISSING.into());
    };
    let copies = |t: f64| knots.iter().filter(|&&x| x == t).count();
    if copies(lo) != q + 1 || copies(hi) != q + 1 {
        return Err(Refusal::Cause(ExtendCause::AcrossNotClamped));
    }
    let mut out: Vec<(f64, usize)> = Vec::new();
    for &t in knots.iter().filter(|&&x| x > lo && x < hi) {
        match out.last_mut() {
            Some((x, mult)) if *x == t => *mult += 1,
            _ => out.push((t, 1)),
        }
    }
    Ok(out)
}

/// The curve of degree `q` over the clamped `knots` cut into its Bezier pieces: their points
/// in order, `q + 1` a piece, consecutive pieces sharing their joint point (every interior
/// knot inserted up to multiplicity `q`).
fn bezier_pieces(curve: &[H], knots: &[f64], q: usize) -> Made<Vec<H>> {
    let mut c = NurbsCurve::<4>::new(KnotVector::new(q, knots.to_vec())?, curve.to_vec(), None)?;
    for (t, mult) in interior_knots(knots, q)? {
        if mult < q {
            c = c.insert_knot(t, q - mult)?;
        }
    }
    Ok(c.points().to_vec())
}

/// The product of the curve `a` and the scalar curve `w`, both in Bezier pieces of degree `q`
/// ([`bezier_pieces`]), in Bezier pieces of degree `2 q`; `pm` is the Bernstein product
/// matrix of `q` and `q`.
fn times(a: &[H], w: &[f64], pm: &[Vec<f64>], q: usize) -> Made<Vec<H>> {
    let span = a.len().saturating_sub(1);
    let (Some(0), Some(pieces)) = (span.checked_rem(q), span.checked_div(q)) else {
        return Err(MISSING.into());
    };
    if a.is_empty() || a.len() != w.len() {
        return Err(MISSING.into());
    }
    let mut out = Vec::with_capacity(2 * q * pieces + 1);
    for piece in 0..pieces {
        let base = piece * q;
        // a joint is the previous piece's last point
        for k in usize::from(piece > 0)..=2 * q {
            let mut c = [0.0_f64; 4];
            for i in k.saturating_sub(q)..=k.min(q) {
                let (Some(&ai), Some(&wj), Some(&m)) = (
                    a.get(base + i),
                    w.get(base + k - i),
                    pm.get(k).and_then(|r| r.get(i)),
                ) else {
                    return Err(MISSING.into());
                };
                c = lin(1.0, c, m * wj, ai);
            }
            out.push(c);
        }
    }
    Ok(out)
}

/// The knots across of [`times`]' result: the ends `2 q + 1` times, each interior knot of
/// `joints` `2 q` times, from the clamped `knots`.
fn product_knots(knots: &[f64], joints: &[(f64, usize)], q: usize) -> Made<Vec<f64>> {
    let (Some(&lo), Some(&hi)) = (knots.first(), knots.last()) else {
        return Err(MISSING.into());
    };
    let mut out = vec![lo; 2 * q + 1];
    for &(t, _) in joints {
        out.extend(core::iter::repeat_n(t, 2 * q));
    }
    out.extend(core::iter::repeat_n(hi, 2 * q + 1));
    Ok(out)
}
