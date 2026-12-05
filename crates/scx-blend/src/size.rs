// Written for solidcorex. Apache-2.0.
//! Sizes (row `BL17`; research 80 §2.7): what an ask names, and the blend definition's
//! [`scx_surface::blend::Size`] it becomes at an edge.
//!
//! An ask's [`Size`] is what the caller means: a ball's radius, a chord's width, or a
//! chamfer's distances back from the edge. The definition keeps what the station solves
//! for: how far the point whose feet are the rails stands off each support. A ball stands
//! off both by its radius ([`scx_surface::blend::Size::Constant`]), and a chamfer of
//! unequal setbacks by two offsets ([`scx_surface::blend::Size::Offsets`], a chord only).
//!
//! **A chamfer's offsets.** In the plane square to the edge the supports meet at the wedge
//! angle `a`, the angle of the wedge the ball sits in. A point `r1` off support 1 and `r2`
//! off support 2 has its feet at the setbacks
//!
//! ```text
//! d1 = (r2 + r1 cos a) / sin a,   d2 = (r1 + r2 cos a) / sin a
//! ```
//!
//! along supports 1 and 2 (the two right triangles of the edge, the point and its feet), so
//! `r1 = (d2 - d1 cos a) / sin a` and `r2 = (d1 - d2 cos a) / sin a`. An offset that is not
//! positive is a chamfer that folds: the chord would leave the wedge ([`SizeError::Folds`]).
//! A distance `d` along support 1 and the chamfer's angle `θ` to it set
//! `d2 = d sin θ / sin(a + θ)` (the triangle of the edge and the two feet, by the law of
//! sines), with `a + θ < π` ([`SizeError::AngleTooLarge`]). Equal setbacks `d` are a ball's
//! chord: the radius `d tan(a/2)` twice.
//!
//! The wedge is read at the edge's middle. Where the supports have an analytic class (two
//! planes, a plane square to a cylinder's or cone's axis, coaxial pairs: the definition's
//! `exact()`) it is the same all along, and so are the setbacks: the middle's offsets are the
//! chamfer, and its closed form stays. Elsewhere the wedge varies, and a chamfer of
//! distances (equal or two) holds its setbacks at every station instead
//! ([`DefSize::Setbacks`], the 80 `BL17c` write-up): each foot lies its distance back from
//! the edge along its support's tangent plane, square to the spine, read in the plane of the
//! two feet's normals. A distance and angle is converted at the middle: by the wedge where
//! both supports' sections square to the edge are lines, and beside a curved face by the
//! true chamfer's feet, its line ending on that face (row `BL30`, `crate::angle`).
//!
//! A chamfer is a chord: asked with another section it is refused
//! ([`SizeError::ChamferNeedsChord`]), never quietly rounded.
//!
//! **A law** ([`EdgeLaw`], the 80 `BL17b` write-up) is a radius or chord width varying along
//! one edge: polynomial pieces in Bernstein form, the first value at the vertex `from` and
//! the last at the edge's other vertex. One piece is [`EdgeLaw::new`]; a B-spline
//! ([`EdgeLaw::bspline`], row `PT200`) has a piece per knot span, each over its share of
//! the edge's parameter. The blend cuts the edge at the breaks (`crate::law_split`), and
//! on each piece of the edge the law's piece becomes the definition's
//! [`scx_surface::blend::Law`] over the edge's parameter ([`EdgeLaw::on`]), and the station
//! reads it at every point, so every certificate holds the varying size. The trace reaches by
//! the top of the law's certified range over the edge, refuses a law whose range there is
//! not above zero ([`SizeError::LawNotPositive`]), and past an open end marches no further
//! than the law stays, certified, above half its least value on the edge. A law that is zero
//! at an end of its chain ([`EdgeLaw::zero_end`], row `PF535`) is marched to that end, where
//! the rails meet on the vertex and the round closes to a point.

use core::f64::consts::PI;
use core::fmt;
use std::sync::Arc;

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::{LAW_VALUES, Law, LawError, LawRound, Measure, Section, Size as DefSize};

/// The size an ask names (module docs).
///
/// A law is shared (`Arc`), so a constant size carries no law storage and cloning a size
/// never copies the pieces.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Size {
    /// A ball of this radius: the round's size, or with [`Section::Chord`] the chord across
    /// the ball's feet.
    Radius(Length),
    /// The distance between the two feet, the same at every station; the radius follows
    /// from the wedge.
    ChordWidth(Length),
    /// A chamfer's distances back from the edge (a [`Section::Chord`] only).
    Chamfer(Chamfer),
    /// A radius or chord width varying along the edge (module docs).
    Law(Arc<EdgeLaw>),
}

/// The most pieces an [`EdgeLaw`] holds: a B-spline law of up to this many polynomial
/// pieces (distinct knot spans).
pub const LAW_PIECES: usize = 8;

/// Two slopes at a break differ, and the law has a corner there, past this share of their
/// size: the pin's `corner_parameters` test, `|dl - dr| > 1e-12 (1 + |dl| + |dr|)`.
const CORNER_SHARE: f64 = 1e-12;

/// The most edges, pieces of edges included, an [`EdgeLaw`] is placed on
/// ([`EdgeLaw::placed`]).
pub const LAW_PLACES: usize = 2 * LAW_PIECES;

/// A radius or chord width varying along an edge, or a tangent chain of edges, from its
/// vertex `from` to the far end (module docs): one or more polynomial pieces in Bernstein
/// form, each over its own part of the run.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeLaw {
    measure: Measure,
    round: LawRound,
    values: [[f64; LAW_VALUES]; LAW_PIECES],
    count: usize,
    pieces: usize,
    breaks: [f64; LAW_PIECES + 1],
    from: VertexId,
    place: [Option<(EdgeId, [f64; 2])>; LAW_PLACES],
}

impl EdgeLaw {
    /// The law of `measure` asking for `round` ([`LawRound`]), one polynomial piece with
    /// Bernstein values `values` (two to four), the first at vertex `from`.
    ///
    /// # Errors
    ///
    /// [`SizeError::Law`] for values a [`Law`] does not take.
    pub fn new(
        measure: Measure,
        round: LawRound,
        values: &[Length],
        from: VertexId,
    ) -> Result<Self, SizeError> {
        let mm: Vec<f64> = values.iter().map(|l| l.mm()).collect();
        let mut out = Self {
            measure,
            round,
            values: [[0.0; LAW_VALUES]; LAW_PIECES],
            count: mm.len(),
            pieces: 1,
            breaks: [1.0; LAW_PIECES + 1],
            from,
            place: [None; LAW_PLACES],
        };
        out.breaks[0] = 0.0;
        out.put(0, &mm)?;
        Ok(out)
    }

    /// The B-spline law of `measure` asking for `round` ([`LawRound`]): degree `degree` (one
    /// to three), clamped `knots` (nondecreasing, the first and last `degree + 1` each equal,
    /// no interior knot repeated more than `degree` times) and control values `values`, the
    /// first at vertex `from` and the knots' range mapped onto the edge by length of
    /// parameter. Its pieces are its knot spans, each a polynomial in Bernstein form (Bézier
    /// extraction by knot insertion, Boehm); a knot repeated `degree` times is a corner. A
    /// law of one span, or whose pieces lie on one line, is [`EdgeLaw::new`]'s.
    ///
    /// # Errors
    ///
    /// [`SizeError::LawKnots`] for a degree, knot count or knot vector not as above,
    /// [`SizeError::LawPieces`] for more than [`LAW_PIECES`] spans, [`SizeError::Law`]
    /// for a piece's values a [`Law`] does not take (one below zero, or a piece of all zeros), and
    /// [`SizeError::LawPinched`] for a zero strictly inside the edge.
    pub fn bspline(
        measure: Measure,
        round: LawRound,
        degree: usize,
        knots: &[f64],
        values: &[Length],
        from: VertexId,
    ) -> Result<Self, SizeError> {
        let p = degree;
        let bad = SizeError::LawKnots {
            degree,
            knots: knots.len(),
            values: values.len(),
        };
        if !(1..LAW_VALUES).contains(&p) || knots.len() != values.len() + p + 1 {
            return Err(bad);
        }
        let (Some(&u0), Some(&u1)) = (knots.first(), knots.last()) else {
            return Err(bad);
        };
        let clamped = knots.iter().take(p + 1).all(|&k| k == u0)
            && knots.iter().rev().take(p + 1).all(|&k| k == u1);
        let sorted = knots.windows(2).all(|w| matches!(w, [a, b] if a <= b));
        if !(clamped && sorted && u0.is_finite() && u1.is_finite() && u0 < u1) {
            return Err(bad);
        }
        // the distinct interior knots, each with its multiplicity
        let mut interior: Vec<(f64, usize)> = Vec::new();
        for &k in knots.iter().filter(|&&k| k > u0 && k < u1) {
            match interior.last_mut() {
                Some((u, m)) if *u == k => *m += 1,
                _ => interior.push((k, 1)),
            }
        }
        if interior.iter().any(|&(_, m)| m > p) {
            return Err(bad);
        }
        let pieces = interior.len() + 1;
        if pieces > LAW_PIECES {
            return Err(SizeError::LawPieces { pieces });
        }
        // each interior knot raised to multiplicity `p`: the control values are then the
        // pieces' Bernstein values, neighbours sharing their end value
        let mut u = knots.to_vec();
        let mut pts: Vec<f64> = values.iter().map(|l| l.mm()).collect();
        for &(k, m) in &interior {
            for _ in m..p {
                insert_knot(&mut u, &mut pts, p, k);
            }
        }
        let mut out = Self {
            measure,
            round,
            values: [[0.0; LAW_VALUES]; LAW_PIECES],
            count: p + 1,
            pieces,
            breaks: [1.0; LAW_PIECES + 1],
            from,
            place: [None; LAW_PLACES],
        };
        out.breaks[0] = 0.0;
        for (slot, &(k, _)) in out.breaks.iter_mut().skip(1).zip(&interior) {
            *slot = (k - u0) / (u1 - u0);
        }
        for j in 0..pieces {
            let piece = pts.get(j * p..=j * p + p).ok_or(bad)?.to_vec();
            out.put(j, &piece)?;
        }
        // zero is a pin's allowed end radius, and a pinch only strictly inside the edge
        if let Some(at) = (1..pieces).find(|&j| out.values(j).first() == Some(&0.0)) {
            return Err(SizeError::LawPinched { at });
        }
        // pieces on one line are the one line: a single piece, so the edge is not cut
        if pieces > 1 && out.is_line() {
            let ends = [pts.first(), pts.last()];
            if let [Some(&a), Some(&b)] = ends {
                return Self::new(
                    measure,
                    round,
                    &[Length::from_mm(a), Length::from_mm(b)],
                    from,
                );
            }
        }
        Ok(out)
    }

    /// Whether every piece is linear and no break is a corner: the law is one line.
    fn is_line(&self) -> bool {
        let straight = |v: &[f64]| match (v.first(), v.last()) {
            (Some(&a), Some(&b)) => {
                let n = v.len().saturating_sub(1).max(1) as f64;
                v.iter().enumerate().all(|(i, &x)| {
                    let on = a + (b - a) * i as f64 / n;
                    (x - on).abs() <= CORNER_SHARE * (1.0 + a.abs() + b.abs())
                })
            }
            _ => false,
        };
        (0..self.pieces).all(|j| straight(self.values(j)))
            && (1..self.pieces).all(|j| !self.corner(j))
    }

    /// Sets piece `j`'s values, checked as a [`Law`]'s.
    fn put(&mut self, j: usize, mm: &[f64]) -> Result<(), SizeError> {
        let law = Law::new(self.measure, self.round, mm, 0.0, 1.0)
            .map_err(|cause| SizeError::Law { cause })?;
        if let Some(row) = self.values.get_mut(j) {
            for (slot, x) in row.iter_mut().zip(law.values()) {
                *slot = *x;
            }
        }
        Ok(())
    }

    /// What it measures.
    #[must_use]
    pub const fn measure(&self) -> Measure {
        self.measure
    }

    /// Which round it asks for.
    #[must_use]
    pub const fn round(&self) -> LawRound {
        self.round
    }

    /// How many polynomial pieces it has.
    #[must_use]
    pub const fn pieces(&self) -> usize {
        self.pieces
    }

    /// Piece `j`'s Bernstein values, millimetres (empty past the last piece).
    #[must_use]
    pub fn values(&self, j: usize) -> &[f64] {
        self.values
            .get(j)
            .filter(|_| j < self.pieces)
            .and_then(|v| v.get(..self.count))
            .unwrap_or(&[])
    }

    /// Where the pieces meet, as fractions of the edge's parameter from `from` (`0` and `1`
    /// at the ends included): piece `j` runs from `breaks()[j]` to `breaks()[j + 1]`.
    #[must_use]
    pub fn breaks(&self) -> &[f64] {
        self.breaks.get(..=self.pieces).unwrap_or(&[])
    }

    /// Whether the law has a corner at its interior break `j` (from 1): the pieces' slopes
    /// there differ (the pin's `corner_parameters` test, [`CORNER_SHARE`]).
    #[must_use]
    pub fn corner(&self, j: usize) -> bool {
        if j == 0 || j >= self.pieces {
            return false;
        }
        let (l, r) = (self.values(j - 1), self.values(j));
        let n = self.count.saturating_sub(1) as f64;
        let (Some(&b0), Some(&b1), Some(&b2)) = (
            self.breaks.get(j - 1),
            self.breaks.get(j),
            self.breaks.get(j + 1),
        ) else {
            return false;
        };
        let (Some(&lp), Some(&ll), Some(&r0), Some(&r1)) = (
            l.get(l.len().saturating_sub(2)),
            l.last(),
            r.first(),
            r.get(1),
        ) else {
            return false;
        };
        let dl = n * (ll - lp) / (b1 - b0);
        let dr = n * (r1 - r0) / (b2 - b1);
        (dl - dr).abs() > CORNER_SHARE * (1.0 + dl.abs() + dr.abs())
    }

    /// Whether the law is zero at one of its ends (the pin allows it): the first value of
    /// the first piece, or the last of the last. The round runs out at the vertex there,
    /// its rails meeting on it.
    #[must_use]
    pub fn zero_end(&self) -> bool {
        self.zero_at_end(true) || self.zero_at_end(false)
    }

    /// Whether the law is zero at its first end (`first`, at [`EdgeLaw::from`]), or its last.
    pub(crate) fn zero_at_end(&self, first: bool) -> bool {
        let v = if first {
            self.values(0).first()
        } else {
            self.values(self.pieces.saturating_sub(1)).last()
        };
        v == Some(&0.0)
    }

    /// The vertex the first value is at.
    #[must_use]
    pub const fn from(&self) -> VertexId {
        self.from
    }

    /// The largest value: the law's top over the edge.
    #[must_use]
    pub fn largest(&self) -> f64 {
        (0..self.pieces)
            .flat_map(|j| self.values(j).iter().copied())
            .fold(0.0, f64::max)
    }

    /// The law placed on `edge`: `place` is the parameters at which the edge's curve,
    /// carried on linearly, would be at fractions `0` and `1` of the law, which
    /// [`EdgeLaw::on`] then reads in place of the edge's own ends. Set where the blend runs
    /// the law along a tangent chain (each edge its share) or cuts an edge at the law's
    /// breaks (each piece on the same curve). Once placed, the law is on its placed edges
    /// only. `None` past [`LAW_PLACES`] edges.
    #[must_use]
    pub fn placed(mut self, edge: EdgeId, place: [f64; 2]) -> Option<Self> {
        let slot = self
            .place
            .iter_mut()
            .find(|p| p.is_none_or(|(e, _)| e == edge))?;
        *slot = Some((edge, place));
        Some(self)
    }

    /// The definition's law on `edge`, whose parameter runs over `interval` from its vertex
    /// `ends[0]` to `ends[1]`: the piece the edge lies on, mapped onto the edge's parameter.
    /// The law runs from `from` over the edge's own ends, unless the law was
    /// [`EdgeLaw::placed`].
    ///
    /// # Errors
    ///
    /// [`SizeError::LawNotOnEdge`] when the law is placed but not on `edge`, or not placed
    /// and `from` is neither end of the edge, or the edge is closed on itself (both ends one
    /// vertex, so the law has no start);
    /// [`SizeError::LawBreaks`] when the edge runs across a break (not cut there);
    /// [`SizeError::Law`] for an interval of no length.
    pub fn on(
        &self,
        edge: EdgeId,
        interval: [f64; 2],
        ends: [VertexId; 2],
    ) -> Result<Law, SizeError> {
        let [ta, tb] = interval;
        let not_on = SizeError::LawNotOnEdge {
            edge,
            from: self.from,
        };
        let placed = self.place.iter().flatten().find(|(e, _)| *e == edge);
        let [tf, to] = match (placed, ends) {
            (Some(&(_, place)), _) => place,
            (None, _) if self.place.iter().any(Option::is_some) => return Err(not_on),
            (None, [a, b]) if a == b => return Err(not_on),
            (None, [a, _]) if a == self.from => [ta, tb],
            (None, [_, b]) if b == self.from => [tb, ta],
            (None, _) => return Err(not_on),
        };
        let length = to - tf;
        let frac = |t: f64| (t - tf) / length;
        let (fa, fb) = (frac(ta), frac(tb));
        let (lo, hi) = (fa.min(fb), fa.max(fb));
        let mid = 0.5 * (lo + hi);
        let breaks = self.breaks();
        let j = breaks
            .iter()
            .skip(1)
            .take(self.pieces.saturating_sub(1))
            .take_while(|&&b| b <= mid)
            .count();
        let (Some(&b0), Some(&b1)) = (breaks.get(j), breaks.get(j + 1)) else {
            return Err(SizeError::LawBreaks { edge });
        };
        // the edge lies inside its piece, within a rounding of the break
        let slack = 1e-9;
        if (j > 0 && lo < b0 - slack) || (j + 1 < self.pieces && hi > b1 + slack) {
            return Err(SizeError::LawBreaks { edge });
        }
        let origin = tf + b0 * length;
        let scale = 1.0 / ((b1 - b0) * length);
        Law::new(self.measure, self.round, self.values(j), origin, scale)
            .map_err(|cause| SizeError::Law { cause })
    }
}

/// Inserts knot `u` (inside the knots' range) once into the degree-`p` B-spline of knots
/// `knots` and control values `pts` (Boehm): the curve is unchanged.
fn insert_knot(knots: &mut Vec<f64>, pts: &mut Vec<f64>, p: usize, u: f64) {
    let Some(k) = knots.iter().rposition(|&x| x <= u) else {
        return;
    };
    let mut q = Vec::with_capacity(pts.len() + 1);
    for i in 0..=pts.len() {
        let v = if i + p <= k {
            pts.get(i).copied()
        } else if i > k {
            pts.get(i - 1).copied()
        } else {
            match (knots.get(i), knots.get(i + p), pts.get(i - 1), pts.get(i)) {
                (Some(&ui), Some(&up), Some(&a), Some(&b)) => {
                    let w = (u - ui) / (up - ui);
                    Some((1.0 - w) * a + w * b)
                }
                _ => None,
            }
        };
        q.extend(v);
    }
    knots.insert(k + 1, u);
    *pts = q;
}

/// A chamfer's distances back from the edge along its two faces (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Chamfer {
    /// The same setback along both faces.
    Equal(Length),
    /// `first` back along `along`, `second` back along the edge's other face.
    Distances {
        /// The setback along `along`.
        first: Length,
        /// The setback along the other face.
        second: Length,
        /// The face the first setback is along; one of each asked edge's two faces.
        along: FaceId,
    },
    /// `distance` back along `along`, the chamfer at `angle` (radians) to that face.
    DistanceAngle {
        /// The setback along `along`.
        distance: Length,
        /// The chamfer's angle to `along`, `0 < angle < π - a` for the wedge angle `a`.
        angle: f64,
        /// The face the setback and angle are measured on.
        along: FaceId,
    },
}

impl Chamfer {
    /// The chamfer with its first face, if it names one, `to` of it.
    pub(crate) fn with_along(self, to: impl FnOnce(FaceId) -> FaceId) -> Self {
        match self {
            Self::Equal(_) => self,
            Self::Distances {
                first,
                second,
                along,
            } => Self::Distances {
                first,
                second,
                along: to(along),
            },
            Self::DistanceAngle {
                distance,
                angle,
                along,
            } => Self::DistanceAngle {
                distance,
                angle,
                along: to(along),
            },
        }
    }
}

impl Size {
    /// The largest length the size names: the scale the edge reads (smooth or sharp, the
    /// knife-edge rule) are judged at.
    #[must_use]
    pub fn scale(&self) -> Length {
        match *self {
            Self::Law(ref law) => Length::from_mm(law.largest()),
            Self::Radius(l) | Self::ChordWidth(l) | Self::Chamfer(Chamfer::Equal(l)) => l,
            Self::Chamfer(Chamfer::Distances { first, second, .. }) => {
                if first.mm() >= second.mm() {
                    first
                } else {
                    second
                }
            }
            Self::Chamfer(Chamfer::DistanceAngle { distance, .. }) => distance,
        }
    }

    /// The size a law makes.
    #[must_use]
    pub fn law(law: EdgeLaw) -> Self {
        Self::Law(Arc::new(law))
    }

    /// The ball's radius where the size is one, else `None`.
    #[must_use]
    pub const fn radius(&self) -> Option<Length> {
        match *self {
            Self::Radius(r) => Some(r),
            _ => None,
        }
    }

    /// A chamfer's setbacks in the trace's support order, `faces`, to be held at every
    /// station ([`DefSize::Setbacks`]; module docs), else `None`: a radius, a chord width,
    /// a law, or a distance and angle (whose second setback follows the wedge).
    ///
    /// # Errors
    ///
    /// [`SizeError::NotPositive`] for a setback not finite and above zero,
    /// [`SizeError::NotAlong`] for `along` not one of `faces`.
    pub fn held(&self, edge: EdgeId, faces: [FaceId; 2]) -> Result<Option<[Length; 2]>, SizeError> {
        let positive = |l: Length| {
            if l.mm().is_finite() && l.mm() > 0.0 {
                Ok(l)
            } else {
                Err(SizeError::NotPositive { size: l })
            }
        };
        match *self {
            Self::Chamfer(Chamfer::Equal(d)) => {
                let d = positive(d)?;
                Ok(Some([d, d]))
            }
            Self::Chamfer(Chamfer::Distances {
                first,
                second,
                along,
            }) => {
                let d = [positive(first)?, positive(second)?];
                match faces {
                    [f, _] if f == along => Ok(Some(d)),
                    [_, f] if f == along => Ok(Some([d[1], d[0]])),
                    _ => Err(SizeError::NotAlong { edge, face: along }),
                }
            }
            _ => Ok(None),
        }
    }

    /// The definition's size at `edge`, whose faces are `faces` in the trace's support
    /// order, across a wedge of angle `wedge` (radians), for `section` (module docs).
    ///
    /// # Errors
    ///
    /// The [`SizeError`] causes.
    pub fn at_wedge(
        &self,
        edge: EdgeId,
        faces: [FaceId; 2],
        wedge: f64,
        section: Section,
    ) -> Result<AtWedge, SizeError> {
        let positive = |l: Length| -> Result<f64, SizeError> {
            let x = l.mm();
            if x.is_finite() && x > 0.0 {
                Ok(x)
            } else {
                Err(SizeError::NotPositive { size: l })
            }
        };
        if !(wedge.is_finite() && wedge > 0.0 && wedge <= PI) {
            return Err(SizeError::NoWedge { edge, wedge });
        }
        let (s, c) = (fmath::sin(wedge), fmath::cos(wedge));
        let half_tan = fmath::tan(0.5 * wedge);
        let ball = |r: f64, size: DefSize| AtWedge {
            size,
            offsets: [r; 2],
            setbacks: [r / half_tan; 2],
        };
        let chamfer = match *self {
            Self::Radius(r) => {
                let r = positive(r)?;
                return Ok(ball(r, DefSize::Constant(Length::from_mm(r))));
            }
            Self::ChordWidth(w) => {
                // feet `w` apart at equal setbacks: `w = 2 d sin(a/2)`, `r = d tan(a/2)`
                let d = positive(w)? / (2.0 * fmath::sin(0.5 * wedge));
                return Ok(ball(d * half_tan, DefSize::ChordWidth(w)));
            }
            Self::Chamfer(chamfer) => chamfer,
            Self::Law(_) => return Err(SizeError::LawNotMapped { edge }),
        };
        if section != Section::Chord {
            return Err(SizeError::ChamferNeedsChord { section });
        }
        // the setbacks along the asked face and the other, then in the support order
        let (d, along) = match chamfer {
            Chamfer::Equal(d) => {
                let r = positive(d)? * half_tan;
                return Ok(ball(r, DefSize::Constant(Length::from_mm(r))));
            }
            Chamfer::Distances {
                first,
                second,
                along,
            } => ([positive(first)?, positive(second)?], along),
            Chamfer::DistanceAngle {
                distance,
                angle,
                along,
            } => {
                let d = positive(distance)?;
                if !(angle.is_finite() && angle > 0.0) {
                    return Err(SizeError::AngleOutOfRange { angle });
                }
                if angle + wedge >= PI {
                    return Err(SizeError::AngleTooLarge {
                        edge,
                        angle,
                        room: PI - wedge,
                    });
                }
                (
                    [d, d * fmath::sin(angle) / fmath::sin(wedge + angle)],
                    along,
                )
            }
        };
        let [d1, d2] = match faces {
            [f, _] if f == along => d,
            [_, f] if f == along => [d[1], d[0]],
            _ => return Err(SizeError::NotAlong { edge, face: along }),
        };
        let offsets = [(d2 - d1 * c) / s, (d1 - d2 * c) / s];
        if !offsets.iter().all(|r| r.is_finite() && *r > 0.0) {
            return Err(SizeError::Folds { edge, offsets });
        }
        let [r1, r2] = offsets;
        Ok(AtWedge {
            size: DefSize::Offsets([Length::from_mm(r1), Length::from_mm(r2)]),
            offsets,
            setbacks: [d1, d2],
        })
    }
}

/// A law's size at spine parameter `t` across a wedge of angle `wedge` (radians): the
/// definition's [`DefSize::Law`] and the offsets and setbacks of the law's value at `t`
/// (module docs).
///
/// # Errors
///
/// [`SizeError::NoWedge`] for a wedge not inside `(0, π]`, [`SizeError::LawNotPositive`] for
/// a value at `t` not above zero.
pub fn law_at_wedge(law: Law, edge: EdgeId, t: f64, wedge: f64) -> Result<AtWedge, SizeError> {
    if !(wedge.is_finite() && wedge > 0.0 && wedge <= PI) {
        return Err(SizeError::NoWedge { edge, wedge });
    }
    let v = law.at(t);
    if !(v.is_finite() && v > 0.0) {
        return Err(SizeError::LawNotPositive { edge, low: v });
    }
    let half_tan = fmath::tan(0.5 * wedge);
    let r = match law.measure() {
        Measure::Radius => v,
        Measure::ChordWidth => v / (2.0 * fmath::sin(0.5 * wedge)) * half_tan,
    };
    Ok(AtWedge {
        size: DefSize::Law(law),
        offsets: [r; 2],
        setbacks: [r / half_tan; 2],
    })
}

/// An ask's size at one edge (module docs): the definition's size, how far its centre
/// stands off each support, and how far back from the edge its feet lie along each, in
/// the trace's support order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtWedge {
    /// The definition's size.
    pub size: DefSize,
    /// The offsets, in millimetres.
    pub offsets: [f64; 2],
    /// The setbacks, in millimetres.
    pub setbacks: [f64; 2],
}

/// Why an ask's size gives no definition at an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SizeError {
    /// A length is not finite and above zero.
    NotPositive {
        /// The length.
        size: Length,
    },
    /// A chamfer's angle is not finite and above zero.
    AngleOutOfRange {
        /// The angle, radians.
        angle: f64,
    },
    /// The wedge at the edge is not inside `(0, π]`.
    NoWedge {
        /// The edge.
        edge: EdgeId,
        /// The wedge angle read, radians.
        wedge: f64,
    },
    /// The chamfer's angle and the wedge's sum to `π` or more: the chamfer never meets the
    /// other face.
    AngleTooLarge {
        /// The edge.
        edge: EdgeId,
        /// The angle asked.
        angle: f64,
        /// `π` less the wedge: the angle must be below it.
        room: f64,
    },
    /// The chamfer's distances fold at the wedge: an offset is not above zero (a setback at
    /// most the other's times `cos a`), so the chord would leave the wedge.
    Folds {
        /// The edge.
        edge: EdgeId,
        /// The offsets, millimetres.
        offsets: [f64; 2],
    },
    /// The face a chamfer's first distance is along is not one of the edge's.
    NotAlong {
        /// The edge.
        edge: EdgeId,
        /// The face named.
        face: FaceId,
    },
    /// A chamfer was asked with a section other than [`Section::Chord`].
    ChamferNeedsChord {
        /// The section asked.
        section: Section,
    },
    /// A law's values do not make a [`Law`].
    Law {
        /// Why.
        cause: LawError,
    },
    /// A law's vertex `from` is not an end of the edge, or the edge is closed on itself.
    LawNotOnEdge {
        /// The edge.
        edge: EdgeId,
        /// The vertex named.
        from: VertexId,
    },
    /// A law was read at a wedge without its edge's map ([`Size::at_wedge`]; the trace maps
    /// it with [`EdgeLaw::on`] and reads it with [`law_at_wedge`]).
    LawNotMapped {
        /// The edge.
        edge: EdgeId,
    },
    /// A law's certified range over its edge is not above zero: `low` is its bottom. A law
    /// zero only at an end of its chain is built, except beside a round of some width at the
    /// vertex there, on a closed chain, and under a [`Section::Smooth`].
    LawNotPositive {
        /// The edge.
        edge: EdgeId,
        /// The range's bottom, millimetres.
        low: f64,
    },
    /// A B-spline law is zero strictly inside its edge, at its `break`th interior break (the
    /// pin's `law_pinches`: a zero is allowed at an end only).
    LawPinched {
        /// The interior break, from 1.
        at: usize,
    },
    /// A B-spline law's degree, knot count or knots are not a clamped law's
    /// ([`EdgeLaw::bspline`]).
    LawKnots {
        /// The degree asked.
        degree: usize,
        /// The knots given.
        knots: usize,
        /// The control values given.
        values: usize,
    },
    /// A B-spline law has more than [`LAW_PIECES`] spans.
    LawPieces {
        /// The spans it has.
        pieces: usize,
    },
    /// An edge runs across a break of its law: the blend reads a law one piece at a time,
    /// on the edge cut at its breaks.
    LawBreaks {
        /// The edge.
        edge: EdgeId,
    },
    /// A law asked on several edges that are not one open chain from its `from` (the pin's
    /// `chain_of_radii`, #19147), or one whose edge has no speed at an end, or a chain cut
    /// into more than [`LAW_PLACES`] edges.
    LawChain {
        /// The edge that does not run on.
        edge: EdgeId,
    },
    /// A distance-and-angle chamfer is measured along a face whose section square to the
    /// edge is curved: no reading of the distance on it is settled (row `BL30`; Open).
    AlongCurved {
        /// The edge.
        edge: EdgeId,
        /// The face measured along.
        face: FaceId,
    },
    /// A distance-and-angle chamfer's line never meets the other face's curved section
    /// inside the wedge.
    AngleMissesFace {
        /// The edge.
        edge: EdgeId,
        /// The angle asked, radians.
        angle: f64,
    },
    /// A distance-and-angle chamfer beside a curved face whose supports have no class that
    /// keeps the section the same along the edge: the true chamfer is not one pair of
    /// offsets, and the per-station definition is not built (row `BL30`; Open).
    AngleNotHeld {
        /// The edge.
        edge: EdgeId,
    },
}

impl SizeError {
    /// The cause's kind (research 62 §10): every one is a refused request.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotPositive { .. } => "size_not_positive",
            Self::AngleOutOfRange { .. } => "size_angle_out_of_range",
            Self::NoWedge { .. } => "size_no_wedge",
            Self::AngleTooLarge { .. } => "size_angle_too_large",
            Self::Folds { .. } => "size_folds",
            Self::NotAlong { .. } => "size_not_along",
            Self::ChamferNeedsChord { .. } => "size_chamfer_needs_chord",
            Self::Law { .. } => "size_law",
            Self::LawNotOnEdge { .. } => "size_law_not_on_edge",
            Self::LawNotMapped { .. } => "size_law_not_mapped",
            Self::LawNotPositive { .. } => "size_law_not_positive",
            Self::LawPinched { .. } => "size_law_pinched",
            Self::LawKnots { .. } => "size_law_knots",
            Self::LawPieces { .. } => "size_law_pieces",
            Self::LawBreaks { .. } => "size_law_breaks",
            Self::LawChain { .. } => "size_law_chain",
            Self::AlongCurved { .. } => "size_along_curved",
            Self::AngleMissesFace { .. } => "size_angle_misses_face",
            Self::AngleNotHeld { .. } => "size_angle_not_held",
        }
    }
}

impl fmt::Display for SizeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotPositive { size } => {
                write!(f, "the size {} mm is not finite and above zero", size.mm())
            }
            Self::AngleOutOfRange { angle } => {
                write!(
                    f,
                    "the chamfer's angle {angle} is not finite and above zero"
                )
            }
            Self::NoWedge { wedge, .. } => {
                write!(f, "the wedge {wedge} at the edge is not inside (0, pi]")
            }
            Self::AngleTooLarge { angle, room, .. } => write!(
                f,
                "the chamfer's angle {angle} at the edge is not below {room}, pi less \
                 the wedge"
            ),
            Self::Folds { offsets, .. } => write!(
                f,
                "the chamfer's distances ({} mm and {} mm) fold at the edge",
                offsets[0], offsets[1]
            ),
            Self::NotAlong { .. } => {
                write!(f, "the face is not one of the edge's faces")
            }
            Self::ChamferNeedsChord { section } => {
                write!(
                    f,
                    "a chamfer takes a chord section, not a {section} section"
                )
            }
            Self::Law { cause } => write!(f, "the size law does not build: {cause}"),
            Self::LawNotOnEdge { .. } => write!(
                f,
                "the size law's vertex is not an end of the edge (or the edge \
                 is closed)"
            ),
            Self::LawNotMapped { .. } => {
                write!(
                    f,
                    "the size law at the edge was read without its edge's map"
                )
            }
            Self::LawNotPositive { low, .. } => write!(
                f,
                "the size law at the edge falls to {low} mm, not above zero, on the edge"
            ),
            Self::LawKnots {
                degree,
                knots,
                values,
            } => write!(
                f,
                "a B-spline law of degree {degree} with {knots} knots and {values} values is \
                 not a clamped law of degree 1 to 3"
            ),
            Self::LawPinched { at } => {
                write!(f, "the size law is zero at its interior break {at}")
            }
            Self::LawPieces { pieces } => write!(
                f,
                "a B-spline law of {pieces} spans has more than {LAW_PIECES} pieces"
            ),
            Self::LawBreaks { .. } => {
                write!(f, "the edge runs across a break of its size law")
            }
            Self::LawChain { .. } => write!(
                f,
                "a size law's chain of edges does not run on through the edge as one \
                 open tangent chain from its start"
            ),
            Self::AlongCurved { .. } => write!(
                f,
                "a distance-and-angle chamfer at the edge is measured along the face \
                 whose section is curved"
            ),
            Self::AngleMissesFace { angle, .. } => write!(
                f,
                "the chamfer's line at angle {angle} at the edge never meets the other face"
            ),
            Self::AngleNotHeld { .. } => write!(
                f,
                "the distance-and-angle chamfer at the edge beside a curved face varies \
                 along the edge (no analytic class holds it)"
            ),
        }
    }
}

impl std::error::Error for SizeError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Law { cause } => Some(cause),
            _ => None,
        }
    }
}
