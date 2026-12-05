// Written for solidcorex. Apache-2.0.
//! A curve extended past an end by a distance along it or to a parameter, with the
//! continuity asked for (the pin's `crv_adv::p1::Curve::extend_by_dist_at_depth` and
//! `extend_by_param_dist_at_depth`, SMLib's `ST_curxcdr` and `ST_curxcrr` behind
//! `N_CrvExtendByDist` and `N_CrvExtendByParamDist`). The curve keeps its domain and its
//! points there; the extension gets new spans past the end.
//!
//! - [`Continuation::Tangent`] (`NL_G1`): a straight piece along the end leg of the control
//!   polygon, degree-raised, the joint knot of multiplicity `p`. Its parameter speed is the
//!   end's, so a polynomial curve is C1 across.
//! - [`Continuation::Mirrored`] (`NL_G2`): the end piece of about the extension's length
//!   reflected in the plane through the end point normal to the end leg, and run back, its
//!   knots mirrored about the end. A reflection keeps the curvature, so the joint is G2.
//!   Extensions longer than the pin's limits (`0.9313` of the curve's length, `0.9213` of its
//!   domain) are made in two steps, each of which may again.
//! - [`Continuation::Polynomial`] (`NL_CMAX`): the end span's polynomial continued
//!   ([`NurbsCurve::extended`]), and the joint knot then removed as far as
//!   [`MODEL_TOL`] allows ([`NurbsCurve::remove_knot`], certified), so the curve is as
//!   smooth as the end span across.
//!
//! By a distance, the extension's arc length is aimed at the distance as the pin aims it: the
//! mirrored piece's parameter range is stepped and refined until its length is within 5%,
//! the polynomial span's length by up to five secant steps to within 3%; a tangent piece is
//! exact. The lengths are the middles of certified brackets ([`NurbsCurve::length_bracket`])
//! as wide as the pin's relative tolerances, where the pin estimates them.
//!
//! | solidcore at the pin (`nurbs::crv_adv::p1`) | here |
//! |---|---|
//! | `Curve::extend_by_param_dist_at_depth` | [`NurbsCurve::extended_to_parameter`] |
//! | `Curve::extend_by_dist_at_depth`, `ToleranceKind` | [`NurbsCurve::extended_by_length`], [`Reach`] |
//! | `Continuity`, `CurveEnd` | [`Continuation`], [`CurveEnd`] |
//! | `end_tangent`, `g1_end_cpt`, `moved`, `pf_of` | the tangent piece (the leg falling back to the point before it, the new end point's weight its neighbour's, as the pin's); the mirror plane by a parameter reads the end leg alone, by a length with the fallback, as the pin's |
//! | `reflect_start`, `reflect_end`, `start_mirror_knots`, `end_mirror_knots`, `copy_rest`, `with_mult_p` | the mirrored piece, from [`NurbsCurve::trimmed`] |
//! | `cmax_knot`, `cmax_derivs`, `cmax_new_cpts`, `bad_weight` | [`NurbsCurve::extended`], the pin's weight limits |
//! | `KNOT_TOL`, `MAX_DIST_DEPTH`, `MAX_PARAM_DEPTH`, `MAX_G2_STEPS`, `MODEL_TOL`, `PTOL`, the arc length tolerances `0.01` and `0.005` | the same constants ([`WHOLE_LENGTH_TOL`], [`PIECE_LENGTH_TOL`]) |
//! | `depth_limit` | [`ExtendError::Depth`], [`ExtendError::Steps`] |
//!
//! A start is extended as the end of the reversed curve ([`NurbsCurve::reversed`], exact).

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;

use crate::length::LengthError;
use crate::proportion::CurveEnd;
use crate::{KnotVector, NurbsCurve, NurbsError};

/// The pin's `KN_TOL`: the smallest knot distance an extension creates, relative to the
/// curve's parameter range.
pub const KNOT_TOL: f64 = 1.0e-6;

/// The deepest recursion of [`NurbsCurve::extended_by_length`] (the pin's `MAX_DIST_DEPTH`).
pub const MAX_DIST_DEPTH: usize = 50;

/// The deepest recursion of [`NurbsCurve::extended_to_parameter`] (the pin's
/// `MAX_PARAM_DEPTH`).
pub const MAX_PARAM_DEPTH: usize = 10;

/// The most steps of the mirrored piece's range search by a distance (the pin's
/// `MAX_G2_STEPS`).
pub const MAX_G2_STEPS: usize = 100_000;

/// The pin's `NL_MTOL`: how far the polynomial continuation may move when its joint knot is
/// removed.
pub const MODEL_TOL: f64 = 1.0e-7;

/// The pin's `NL_PTOL`: a curve no longer than this is not extended by a distance.
pub const PTOL: f64 = 1.0e-12;

/// The pin's `NL_WMIN` and `NL_WMAX`: the weights a rational polynomial continuation may
/// make.
pub const WEIGHT_LIMITS: [f64; 2] = [1.0e-3, 100.0];

/// The pin's relative tolerance of the curve's whole arc length (`0.01`).
pub const WHOLE_LENGTH_TOL: f64 = 0.01;

/// The pin's relative tolerance of a piece's arc length in the distance searches (`0.005`).
pub const PIECE_LENGTH_TOL: f64 = 0.005;

/// How an extension continues the curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Continuation {
    /// A straight piece along the end leg (the pin's `NL_G1`).
    Tangent,
    /// The end piece mirrored (`NL_G2`).
    Mirrored,
    /// The end span's polynomial continued (`NL_CMAX`).
    Polynomial,
}

/// How far an extension by a distance reaches.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Reach {
    /// An arc length.
    Absolute(f64),
    /// A share of the curve's arc length.
    Relative(f64),
}

/// Why a curve is not extended.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ExtendError {
    /// The parameter is not finite or not past the end extended.
    NotBeyond {
        /// The parameter.
        parameter: f64,
    },
    /// The distance is not finite and above zero.
    Distance {
        /// The distance.
        distance: f64,
    },
    /// The curve is no longer than [`PTOL`] (the pin's `NL_INP_ERR`).
    TooShort,
    /// The end leg of the control polygon has no direction (the pin's `NL_GEOM_ERR`).
    NoTangent,
    /// Too few control points for the end legs the extension reads.
    TooFewPoints,
    /// The recursion went past its limit.
    Depth {
        /// The depth reached.
        depth: usize,
    },
    /// The mirrored piece's range search stopped moving, or ran past [`MAX_G2_STEPS`].
    Steps {
        /// The steps taken.
        steps: usize,
    },
    /// A rational polynomial continuation makes a weight outside [`WEIGHT_LIMITS`] (the
    /// pin's `NL_WEIGHT_ERR`).
    Weight,
    /// A length has no bracket.
    Length(LengthError),
    /// The extension is not a curve.
    Curve(NurbsError),
}

impl ExtendError {
    /// The error's kind: [`ErrorKind::Exhausted`] for [`ExtendError::Depth`] and
    /// [`ExtendError::Steps`], the cause's own for [`ExtendError::Length`] and
    /// [`ExtendError::Curve`], else [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Depth { .. } | Self::Steps { .. } => ErrorKind::Exhausted,
            Self::Length(e) => e.kind(),
            Self::Curve(e) => e.kind(),
            Self::NotBeyond { .. }
            | Self::Distance { .. }
            | Self::TooShort
            | Self::NoTangent
            | Self::TooFewPoints
            | Self::Weight => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotBeyond { .. } => "extend_not_beyond",
            Self::Distance { .. } => "extend_distance",
            Self::TooShort => "extend_too_short",
            Self::NoTangent => "extend_no_tangent",
            Self::TooFewPoints => "extend_too_few_points",
            Self::Depth { .. } => "extend_depth",
            Self::Steps { .. } => "extend_steps",
            Self::Weight => "extend_weight",
            Self::Length(e) => e.name(),
            Self::Curve(e) => e.name(),
        }
    }
}

impl fmt::Display for ExtendError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotBeyond { parameter } => {
                write!(f, "the parameter {parameter} is not past the end extended")
            }
            Self::Distance { distance } => {
                write!(f, "the distance {distance} is not finite and above zero")
            }
            Self::TooShort => f.write_str("the curve has no length to extend by"),
            Self::NoTangent => f.write_str("the end leg of the control polygon has no direction"),
            Self::TooFewPoints => f.write_str("too few control points for the end legs"),
            Self::Depth { depth } => write!(f, "the extension recursed {depth} levels deep"),
            Self::Steps { steps } => {
                write!(
                    f,
                    "the mirrored piece's range was not found in {steps} steps"
                )
            }
            Self::Weight => f.write_str("the continuation makes a weight outside the limits"),
            Self::Length(e) => write!(f, "a length has no bracket: {e}"),
            Self::Curve(e) => write!(f, "the extension is not a curve: {e}"),
        }
    }
}

impl std::error::Error for ExtendError {}

impl From<NurbsError> for ExtendError {
    fn from(e: NurbsError) -> Self {
        Self::Curve(e)
    }
}

impl From<LengthError> for ExtendError {
    fn from(e: LengthError) -> Self {
        Self::Length(e)
    }
}

type Result<T> = core::result::Result<T, ExtendError>;

/// `x * (1 / w)`, the pin's Euclidean point of a homogeneous one.
fn euclid<const D: usize>(wp: [f64; D], w: f64) -> [f64; D] {
    let r = 1.0 / w;
    wp.map(|x| x * r)
}

fn sub<const D: usize>(a: [f64; D], b: [f64; D]) -> [f64; D] {
    let mut out = a;
    for (o, y) in out.iter_mut().zip(b) {
        *o -= y;
    }
    out
}

fn norm<const D: usize>(a: [f64; D]) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// `a / |a|` and `|a|`; `None` for a vector with no direction.
fn unit<const D: usize>(a: [f64; D]) -> Option<([f64; D], f64)> {
    let m = norm(a);
    (m > 0.0 && m.is_finite()).then(|| (a.map(|x| x / m), m))
}

/// The end of a homogeneous polygon: the Euclidean points and weights (`1` when polynomial).
struct Polygon<const D: usize> {
    points: Vec<[f64; D]>,
    weighted: Vec<[f64; D]>,
    weights: Vec<f64>,
    rational: bool,
}

impl<const D: usize> Polygon<D> {
    fn of(c: &NurbsCurve<D>) -> Self {
        match c.weights().zip(c.weighted_points()) {
            Some((w, wp)) => Self {
                points: wp.iter().zip(w).map(|(&p, &w)| euclid(p, w)).collect(),
                weighted: wp.to_vec(),
                weights: w.to_vec(),
                rational: true,
            },
            None => Self {
                points: c.points().to_vec(),
                weighted: c.points().to_vec(),
                weights: vec![1.0; c.points().len()],
                rational: false,
            },
        }
    }

    /// The point `i` from the end (`0` the last).
    fn back(&self, i: usize) -> Option<[f64; D]> {
        self.points
            .len()
            .checked_sub(i + 1)
            .and_then(|k| self.points.get(k).copied())
    }

    /// The end leg's direction outwards and length, from the point before the end to the end
    /// (the pin's mirror plane by a parameter, which has no fallback).
    fn end_leg(&self) -> Result<([f64; D], f64)> {
        let end = self.back(0).ok_or(ExtendError::TooFewPoints)?;
        let before = self.back(1).ok_or(ExtendError::TooFewPoints)?;
        unit(sub(end, before)).ok_or(ExtendError::NoTangent)
    }

    /// [`Polygon::end_leg`], else from the point before that to the end where the leg has no
    /// length (the pin's `end_tangent`: the tangent pieces and the mirror plane by a length).
    fn end_leg_or_before(&self) -> Result<([f64; D], f64)> {
        match self.end_leg() {
            Err(ExtendError::NoTangent) => {
                let end = self.back(0).ok_or(ExtendError::TooFewPoints)?;
                let further = self.back(2).ok_or(ExtendError::TooFewPoints)?;
                unit(sub(end, further)).ok_or(ExtendError::NoTangent)
            }
            other => other,
        }
    }
}

impl<const D: usize> NurbsCurve<D> {
    /// The curve extended past `end` to the parameter `parameter`, continued as `how`
    /// asks (module docs; the pin's `extend_by_param_dist_at_depth` from depth 0). The
    /// curve keeps its domain; the new domain ends at `parameter`.
    ///
    /// # Errors
    ///
    /// [`ExtendError::NotBeyond`] for a parameter not past `end`;
    /// [`ExtendError::TooFewPoints`] and [`ExtendError::NoTangent`] for an end leg that
    /// cannot be read; [`ExtendError::Depth`] past [`MAX_PARAM_DEPTH`] mirrored steps;
    /// [`ExtendError::Weight`]; [`ExtendError::Curve`] for the curve operations' own.
    pub fn extended_to_parameter(
        &self,
        parameter: f64,
        end: CurveEnd,
        how: Continuation,
    ) -> Result<Self> {
        match end {
            CurveEnd::End => self.clamped()?.to_parameter_at(parameter, how, 0),
            CurveEnd::Start => Ok(self
                .clamped()?
                .reversed()
                .to_parameter_at(-parameter, how, 0)?
                .reversed()),
        }
    }

    /// The high end extended to `par`, at recursion `depth`.
    fn to_parameter_at(&self, par: f64, how: Continuation, depth: usize) -> Result<Self> {
        if depth > MAX_PARAM_DEPTH {
            return Err(ExtendError::Depth { depth });
        }
        let (a, b) = self.knot_vector().ends();
        if !(par.is_finite() && par > b) {
            return Err(ExtendError::NotBeyond { parameter: par });
        }
        let range = b - a;
        match how {
            Continuation::Tangent => {
                let polygon = Polygon::of(self);
                let (v, mag) = polygon.end_leg_or_before()?;
                let before = self.last_span_start()?;
                let d = mag * ((par - b) / (b - before));
                self.tangent_piece(&polygon, v, d, par)
            }
            Continuation::Mirrored => {
                if par - b > 0.9213 * range {
                    let mid = par - 0.4671 * range;
                    return self.to_parameter_at(mid, how, depth + 1)?.to_parameter_at(
                        par,
                        how,
                        depth + 1,
                    );
                }
                let ktol = KNOT_TOL * range;
                let mut uu = 2.0 * b - par;
                // Snapped to the closest interior knot when it is that close.
                let p = self.degree();
                let knots = self.knots();
                let interior = knots.get(p + 1..knots.len() - p - 1).unwrap_or(&[]);
                let mut closest = f64::MAX;
                let mut at = uu;
                for &k in interior {
                    let d = (uu - k).abs();
                    if d < closest {
                        closest = d;
                        at = k;
                    }
                }
                if closest < ktol {
                    uu = at;
                }
                uu = self.off_upper_knot(uu, ktol);
                let (v, _) = Polygon::of(self).end_leg()?;
                self.mirrored(uu, par, v)
            }
            Continuation::Polynomial => {
                let continued = self.polynomial_to(par)?;
                Ok(continued.remove_knot(b, self.degree(), MODEL_TOL)?.curve)
            }
        }
    }

    /// The start of the last non-empty span (the pin's `U[m - p - 1]`).
    fn last_span_start(&self) -> Result<f64> {
        let knots = self.knots();
        let p = self.degree();
        knots
            .len()
            .checked_sub(p + 2)
            .and_then(|i| knots.get(i).copied())
            .ok_or(ExtendError::TooFewPoints)
    }

    /// `uu` kept off the upper knot of its span, by `ktol` where the span is longer (the
    /// pin's `find_span_and_mult` from the left and its adjustment).
    fn off_upper_knot(&self, uu: f64, ktol: f64) -> f64 {
        let knots = self.knots();
        // The span `[lo, hi)` with `lo < uu <= hi`.
        let i = knots.partition_point(|&k| k < uu);
        let (Some(&hi), Some(&lo)) = (knots.get(i), i.checked_sub(1).and_then(|j| knots.get(j)))
        else {
            return uu;
        };
        if uu != lo && hi - uu < ktol && hi - ktol > lo {
            hi - ktol
        } else {
            uu
        }
    }

    /// The straight piece past the high end `b` to `end`: the end point moved `d` along `v`,
    /// with its neighbour's weight, and `p - 1` points between on the homogeneous line (the
    /// pin's `g1_end_cpt` and degree elevation).
    fn tangent_piece(&self, polygon: &Polygon<D>, v: [f64; D], d: f64, end: f64) -> Result<Self> {
        let p = self.degree();
        let last = polygon.back(0).ok_or(ExtendError::TooFewPoints)?;
        let n = polygon.points.len() - 1;
        let w_prev = *polygon
            .weights
            .get(n.checked_sub(1).ok_or(ExtendError::TooFewPoints)?)
            .ok_or(ExtendError::TooFewPoints)?;
        let mut moved = last;
        for (m, x) in moved.iter_mut().zip(v) {
            *m += d * x;
        }
        let (qe, we) = if polygon.rational {
            (moved.map(|x| x * w_prev), w_prev)
        } else {
            (moved, 1.0)
        };
        let (pn, wn) = (
            *polygon.weighted.get(n).ok_or(ExtendError::TooFewPoints)?,
            *polygon.weights.get(n).ok_or(ExtendError::TooFewPoints)?,
        );
        let mut weighted = polygon.weighted.clone();
        let mut weights = polygon.weights.clone();
        let pf = p as f64;
        for i in 1..p {
            let s = i as f64 / pf;
            let mut q = pn;
            for (x, (&a, &b)) in q.iter_mut().zip(pn.iter().zip(&qe)) {
                *x = (1.0 - s) * a + s * b;
            }
            weighted.push(q);
            weights.push((1.0 - s) * wn + s * we);
        }
        weighted.push(qe);
        weights.push(we);
        let mut knots = self.knots().to_vec();
        knots.pop();
        knots.extend(core::iter::repeat_n(end, p + 1));
        let kv = KnotVector::new(p, knots)?;
        let curve = if polygon.rational {
            Self::from_homogeneous(kv, weighted, weights)?
        } else {
            Self::new(kv, weighted, None)?
        };
        Ok(curve)
    }

    /// The piece `[uu, b]` reflected in the plane through the end point normal to `v`, run
    /// back past `b` to `end`, its interior knots mirrored about `b`.
    fn mirrored(&self, uu: f64, end: f64, v: [f64; D]) -> Result<Self> {
        let (_, b) = self.knot_vector().ends();
        let polygon = Polygon::of(self);
        let origin = polygon.back(0).ok_or(ExtendError::TooFewPoints)?;
        let piece =
            self.trimmed(Extent1d::new(uu, b).ok_or(ExtendError::NotBeyond { parameter: end })?)?;
        let pp = Polygon::of(&piece);
        let p = self.degree();
        let mut weighted = polygon.weighted.clone();
        let mut weights = polygon.weights.clone();
        // The piece's points but its last (the end point), last first, reflected.
        let count = pp.points.len().saturating_sub(1);
        for k in (0..count).rev() {
            let (Some(&x), Some(&w)) = (pp.points.get(k), pp.weights.get(k)) else {
                return Err(ExtendError::TooFewPoints);
            };
            let h: f64 = sub(x, origin).iter().zip(&v).map(|(a, b)| a * b).sum();
            let mut r = x;
            for (y, n) in r.iter_mut().zip(v) {
                *y -= 2.0 * h * n;
            }
            weighted.push(if polygon.rational {
                r.map(|y| y * w)
            } else {
                r
            });
            weights.push(w);
        }
        let mut knots = self.knots().to_vec();
        knots.pop();
        let pk = piece.knots();
        let inner = pk.get(p + 1..pk.len() - p - 1).unwrap_or(&[]);
        knots.extend(inner.iter().rev().map(|&k| 2.0 * b - k));
        knots.extend(core::iter::repeat_n(end, p + 1));
        let kv = KnotVector::new(p, knots)?;
        let curve = if polygon.rational {
            Self::from_homogeneous(kv, weighted, weights)?
        } else {
            Self::new(kv, weighted, None)?
        };
        Ok(curve)
    }

    /// The end span's polynomial continued to `end`, its new weights within the pin's
    /// limits.
    fn polynomial_to(&self, end: f64) -> Result<Self> {
        let (a, _) = self.knot_vector().ends();
        let continued =
            self.extended(Extent1d::new(a, end).ok_or(ExtendError::NotBeyond { parameter: end })?)?;
        if let Some(w) = continued.weights() {
            let new = w.get(self.points().len()..).unwrap_or(&[]);
            if new
                .iter()
                .any(|&x| !(WEIGHT_LIMITS[0]..=WEIGHT_LIMITS[1]).contains(&x))
            {
                return Err(ExtendError::Weight);
            }
        }
        Ok(continued)
    }
}

impl NurbsCurve<3> {
    /// The curve extended past `end` by about the arc length `reach`, continued as `how`
    /// asks (module docs; the pin's `extend_by_dist_at_depth` from depth 0). The curve keeps
    /// its domain and its points there.
    ///
    /// # Errors
    ///
    /// [`ExtendError::Distance`] for a distance not finite and above zero;
    /// [`ExtendError::TooShort`] for a curve no longer than [`PTOL`] (with a relative reach
    /// or a mirrored piece); those of [`NurbsCurve::extended_to_parameter`];
    /// [`ExtendError::Depth`] past [`MAX_DIST_DEPTH`] mirrored steps;
    /// [`ExtendError::Steps`]; [`ExtendError::Length`].
    pub fn extended_by_length(
        &self,
        reach: Reach,
        end: CurveEnd,
        how: Continuation,
    ) -> Result<Self> {
        match end {
            CurveEnd::End => self.clamped()?.by_length_at(reach, how, 0),
            CurveEnd::Start => Ok(self
                .clamped()?
                .reversed()
                .by_length_at(reach, how, 0)?
                .reversed()),
        }
    }

    /// The middle of a length bracket over `[from, to]` no wider than `tolerance` of the
    /// length (the pin's relative arc length tolerance).
    fn length_over(&self, from: f64, to: f64, tolerance: f64) -> Result<f64> {
        let range = Extent1d::new(from, to).ok_or(ExtendError::NotBeyond { parameter: to })?;
        let rough = self.length_bracket(range, f64::MAX)?;
        let b = self.length_bracket(range, tolerance * rough.upper)?;
        Ok(0.5 * (b.lower + b.upper))
    }

    /// The high end extended by `reach`, at recursion `depth`.
    fn by_length_at(&self, reach: Reach, how: Continuation, depth: usize) -> Result<Self> {
        if depth > MAX_DIST_DEPTH {
            return Err(ExtendError::Depth { depth });
        }
        let distance = match reach {
            Reach::Absolute(d) | Reach::Relative(d) => d,
        };
        if !(distance.is_finite() && distance > 0.0) {
            return Err(ExtendError::Distance { distance });
        }
        let (a, b) = self.knot_vector().ends();
        let mut ldst = distance;
        let mut whole = 0.0;
        if matches!(reach, Reach::Relative(_)) || how == Continuation::Mirrored {
            whole = self.length_over(a, b, WHOLE_LENGTH_TOL)?;
            if matches!(reach, Reach::Relative(_)) {
                ldst *= whole;
            }
            if whole <= PTOL {
                return Err(ExtendError::TooShort);
            }
            if how == Continuation::Mirrored && ldst > 0.9313 * whole {
                let dd = 0.4671 * whole;
                return self
                    .by_length_at(Reach::Absolute(ldst - dd), how, depth + 1)?
                    .by_length_at(Reach::Absolute(dd), how, depth + 1);
            }
        }
        let p = self.degree();
        let range = b - a;
        let ktol = KNOT_TOL * range;
        match how {
            Continuation::Tangent => {
                let polygon = Polygon::of(self);
                let (v, mag) = polygon.end_leg_or_before()?;
                let before = self.last_span_start()?;
                let du = (ldst * (b - before) / (p as f64 * mag)).max(ktol);
                self.tangent_piece(&polygon, v, ldst, b + du)
            }
            Continuation::Mirrored => {
                let uu = self.mirror_start(ldst, whole)?;
                let uu = self.off_upper_knot(uu, ktol);
                let (v, _) = Polygon::of(self).end_leg_or_before()?;
                self.mirrored(uu, 2.0 * b - uu, v)
            }
            Continuation::Polynomial => self.polynomial_by_length(ldst),
        }
    }

    /// The parameter `uu` with the arc length over `[uu, b]` about `ldst` (within 5%): stepped
    /// back from `b` by the share of the domain `ldst` is of the length `whole`, then refined
    /// by up to four secant steps (the pin's search).
    fn mirror_start(&self, ldst: f64, whole: f64) -> Result<f64> {
        let (a, b) = self.knot_vector().ends();
        let du = (b - a) * (ldst / whole);
        let mut uu = a - 10.0;
        let (mut ul, mut dl) = (b, 0.0);
        let (mut ur, mut dr);
        let mut steps = 0_usize;
        loop {
            ur = ul;
            dr = dl;
            ul = (ul - du).max(a);
            steps += 1;
            if ul == ur || steps > MAX_G2_STEPS {
                return Err(ExtendError::Steps { steps });
            }
            dl = self.length_over(ul, b, PIECE_LENGTH_TOL)?;
            if (ldst - dl).abs() < ldst * 0.05 || ul == a {
                uu = ul;
                break;
            }
            if dl > ldst {
                break;
            }
        }
        if uu < a {
            for _ in 0..4 {
                uu = ur - (ldst - dr) * ((ur - ul) / (dl - dr));
                let dd = self.length_over(uu, b, PIECE_LENGTH_TOL)?;
                if (ldst - dd).abs() < ldst * 0.05 {
                    break;
                }
                if dd > ldst {
                    ul = uu;
                    dl = dd;
                } else {
                    ur = uu;
                    dr = dd;
                }
            }
        }
        Ok(uu)
    }

    /// The end span's polynomial continued by a span whose arc length is about `ldst` (within
    /// 3%, up to five secant steps from the last span's length; a weight past the limits
    /// halves the step back), then the joint knot removed.
    fn polynomial_by_length(&self, ldst: f64) -> Result<Self> {
        let (_, b) = self.knot_vector().ends();
        let (mut u1, mut d1, mut u2) = (0.0, 0.0, b - self.last_span_start()?);
        let mut continued = None;
        for i in 0..5 {
            let c = match self.polynomial_to(b + u2) {
                Ok(c) => c,
                Err(ExtendError::Weight | ExtendError::Curve(NurbsError::Weight { .. })) => {
                    if i == 4 || u2 <= u1 {
                        return Err(ExtendError::Weight);
                    }
                    u2 = 0.5 * (u1 + u2);
                    continue;
                }
                Err(e) => return Err(e),
            };
            let d2 = c.length_over(b, b + u2, PIECE_LENGTH_TOL)?;
            continued = Some(c);
            if (ldst - d2).abs() < ldst * 0.03 {
                break;
            }
            let step = (u2 - u1) / (d2 - d1);
            if !step.is_finite() {
                break;
            }
            let u3 = u2;
            u2 = u1 + (ldst - d1) * step;
            u1 = u3;
            d1 = d2;
        }
        let continued = continued.ok_or(ExtendError::Weight)?;
        Ok(continued.remove_knot(b, self.degree(), MODEL_TOL)?.curve)
    }
}
