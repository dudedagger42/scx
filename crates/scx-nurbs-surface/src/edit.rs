// Written for solidcorex. Apache-2.0.
//! By-value edits of a NURBS surface: knot insertion, degree elevation, splitting and
//! continuation past the domain in either direction, reversal of a direction, swapping u
//! and v, and affine transforms.
//!
//! Every edit reads `&self` and returns a new surface; nothing edits a surface in place
//! (research 63 §2.2). Insertion, elevation and splitting edit the lines of the net along the
//! direction (the rows along v, the columns along u) as `scx-nurbs`
//! [`CompatibleCurves`]: the knot work is done once, and each line gets the curve edit's
//! arithmetic bit for bit, so the surface versions share the curves' algorithms, checks and
//! accuracy. The edited lines share one knot vector and are checked as curves, so the edited
//! surface is assembled without checking again.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `srf_tool::p1::insert_knot(&Surface, t, mt, Direction)` | [`NurbsSurface::insert_knot`] |
//! | `srf_tool::p2::elevate_degree(&Surface, t, Direction)` | [`NurbsSurface::elevate`] |
//! | `srf_tool::p1::split(&Surface, t, Direction)` | [`NurbsSurface::split`] |
//! | `srf_nurb::Surface::reversed(&self, Direction)`, `reverse(&mut self, Direction)` | [`NurbsSurface::reversed`] |
//! | `srf_basic::Surface::swap_uv(&mut self)` | [`NurbsSurface::swapped`] |
//! | `srf_nurb::Surface::transform(&mut self, &RealMatrix)` | [`NurbsSurface::transformed`], affine only |
//! | `Direction::UV` (both directions at once) | none: one call per direction |
//! | `Surface::extended_by_distance`, Natural mode (`surface/extend.rs`) | [`NurbsSurface::extended`], to a parameter box (no distance solve) |

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, Coarse, CompatibleCurves, KnotVector, NurbsError};

use crate::{Boundary, Net, NetCause, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// A row of a valid surface was refused as a curve.
const LINE: NurbsSurfaceError = NurbsSurfaceError::Defect {
    why: "a line of a valid surface is not a valid curve",
};

/// The edited lines do not share a knot vector or a shape.
pub(crate) const PIECES: NurbsSurfaceError = NurbsSurfaceError::Defect {
    why: "the edited lines do not form one net",
};

impl<const D: usize> NurbsSurface<D> {
    /// The same surface with the knot `t` of `axis` inserted `times` times (the pin's
    /// `srf_tool::insert_knot`; A5.3, Boehm's insertion on each line of the net along
    /// `axis`).
    ///
    /// `t` must lie strictly inside the domain of `axis`, and its multiplicity after the
    /// insertion must not exceed the degree; otherwise this errs with
    /// [`NurbsSurfaceError::Edit`] over the curve's cause
    /// ([`NurbsCurve::insert_knot`]). `times == 0` checks `t` and returns a copy.
    pub fn insert_knot(&self, axis: ParamAxis, t: f64, times: usize) -> Result<Self> {
        let [s] = self.edit_lines(axis, |c| Ok([c.insert_knot(t, times)?]))?;
        Ok(if times == 0 { self.clone() } else { s })
    }

    /// The same surface with the degree of `axis` raised by `times` (the pin's
    /// `srf_tool::elevate_degree`; A5.10, A5.9 on each line along `axis`): every distinct
    /// knot of `axis` gains `times` in multiplicity, so the continuity at each is kept.
    ///
    /// Errs with [`NurbsSurfaceError::Edit`] over the curve's cause
    /// ([`NurbsCurve::elevate`]): `Exhausted` above [`scx_nurbs::MAX_DEGREE`], `Refused`
    /// for unclamped knots, `Unsupported` where a line's rounding bound would pass
    /// [`scx_num::consts::ELEVATION_ERROR`]. The accuracy is the curve's. `times == 0` checks
    /// and returns a copy.
    pub fn elevate(&self, axis: ParamAxis, times: usize) -> Result<Self> {
        let [s] = self.edit_lines(axis, |c| Ok([c.elevate(times)?]))?;
        Ok(if times == 0 { self.clone() } else { s })
    }

    /// The two pieces of the surface either side of `t` along `axis`, below and above (the
    /// pin's `srf_tool::split`): `t` is inserted until its multiplicity is the degree, and
    /// each piece gets end knots of multiplicity `degree + 1` at `t`
    /// ([`NurbsCurve::split`] on each line). The other direction is unchanged.
    ///
    /// `t` must lie strictly inside the domain of `axis` ([`NurbsSurfaceError::Edit`]). The
    /// pin first moves a `t` within `1e-6` of the domain length onto a knot; this splits at
    /// `t` as given.
    pub fn split(&self, axis: ParamAxis, t: f64) -> Result<(Self, Self)> {
        let [below, above] = self.edit_lines(axis, |c| {
            let (l, r) = c.split(t)?;
            Ok([l, r])
        })?;
        Ok((below, above))
    }

    /// The same surface over a domain that covers `to`: along each direction, every line of
    /// the net continued past each end `to` reaches beyond, as its own end piece's polynomial
    /// ([`NurbsCurve::extended`](scx_nurbs::NurbsCurve::extended) on each line, on the
    /// homogeneous points for a rational surface). A direction `to` stays inside is kept
    /// as it is; a `to` inside the domain gives the surface, cloned.
    ///
    /// The surface on its own domain is unchanged, its knots and points bit for bit where
    /// the continued ends' knots are clamped; each continued end becomes an interior knot of
    /// multiplicity equal to the degree, across which the surface is smooth to every order.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Edit`] over the curve's cause: `Refused` with
    /// [`NurbsError::Weight`] where a continued weight is not positive (the denominator may
    /// vanish past the domain), [`NurbsError::PointNotFinite`] where a new point overflows.
    pub fn extended(&self, to: Extent2d) -> Result<Self> {
        Ok(self.extended_bounded(to)?.0)
    }

    /// [`Self::extended`], and a certified bound on how far each control coordinate of the
    /// result (homogeneous on a rational surface, the weights counted) is from the exact
    /// continuation's: [`CompatibleCurves::extended_bounded`](scx_nurbs::CompatibleCurves::extended_bounded)
    /// along u, then along v from that bound. 0 where nothing is continued.
    ///
    /// # Errors
    ///
    /// Those of [`Self::extended`].
    pub fn extended_bounded(&self, to: Extent2d) -> Result<(Self, f64)> {
        let d = self.domain();
        let past =
            |have: Extent1d, want: Extent1d| want.min() < have.min() || want.max() > have.max();
        let mut s = self.clone();
        let mut bound = 0.0;
        for (axis, have, want) in [
            (ParamAxis::U, d.x_interval(), to.x_interval()),
            (ParamAxis::V, d.y_interval(), to.y_interval()),
        ] {
            if past(have, want) {
                let (lines, b) = s
                    .lines(axis)?
                    .extended_bounded(want, bound)
                    .map_err(|cause| NurbsSurfaceError::Edit { axis, cause })?;
                s = s.with_lines(axis, lines)?;
                bound = b;
            }
        }
        Ok((s, bound))
    }

    /// The same surface traversed the other way along `axis`, with that parameter negated:
    /// `S'(-u, v) = S(u, v)` along u, `S'(u, -v) = S(u, v)` along v, on the domain with that
    /// interval negated, as [`NurbsCurve::reversed`](scx_nurbs::NurbsCurve::reversed) does
    /// for a curve (research 63 §3.9). The knots of `axis` are negated in reverse order
    /// ([`KnotVector::negated`](scx_nurbs::KnotVector::negated)) and the net's lines along `axis` reversed. The normal
    /// `∂S/∂u × ∂S/∂v` flips.
    ///
    /// Negation does not round, so the knots, points and weights are kept exactly, the edit is
    /// total, and reversing twice gives the surface back bit for bit. The pin's
    /// `Surface::reversed` reflects about the first and last knots (`U[0] + U[m] - t`), which
    /// rounds each knot and can merge one with a neighbour; this follows the curves instead.
    #[must_use]
    pub fn reversed(&self, axis: ParamAxis) -> Self {
        let knots = self.knot_vector(axis).negated();
        let (u, v) = match axis {
            ParamAxis::U => (knots, self.knot_vector(ParamAxis::V).clone()),
            ParamAxis::V => (self.knot_vector(ParamAxis::U).clone(), knots),
        };
        let rational = self
            .weights()
            .zip(self.weighted_points())
            .map(|(w, wp)| (flip(w, axis), flip(wp, axis)));
        Self::from_valid_parts(u, v, flip(self.points(), axis), rational)
            .with_periods_of(self.periods())
    }

    /// This surface on the knot spans of `axis` that `[lo, hi]` meets: those spans' knots and
    /// the lines of the net they read, the other direction whole. On `[lo, hi]` it is the same
    /// surface. An end of `[lo, hi]` strictly inside the domain lies strictly inside the
    /// piece's domain too, and [`Self::split`] there splits the lines the piece keeps bit for
    /// bit as it splits them on the whole surface (Boehm's insertion reads only the knots and
    /// points about the span it inserts in); an end at or past the domain's keeps that end of
    /// the surface as it is. So a small box of a surface of many spans is cut out without
    /// editing every line. `None` where `[lo, hi]` meets every span: the piece is the surface.
    ///
    /// Errs with [`NurbsSurfaceError::Edit`] when an end is not finite or `hi <= lo`.
    pub fn spans(&self, axis: ParamAxis, lo: f64, hi: f64) -> Result<Option<Self>> {
        let knots = self.knot_vector(axis);
        let edit = |cause| NurbsSurfaceError::Edit { axis, cause };
        if !lo.is_finite() || !hi.is_finite() || lo >= hi {
            return Err(edit(NurbsError::EmptyDomain { at: lo }));
        }
        let (low, high) = knots.ends();
        let p = knots.degree();
        let n = knots.point_count();
        // The first point the span of `lo` from below reads, and the last of `hi`'s from above.
        let first = if lo <= low {
            0
        } else {
            knots
                .span(lo, Approach::Below)
                .map_err(edit)?
                .saturating_sub(p)
        };
        let last = if hi >= high {
            n - 1
        } else {
            knots.span(hi, Approach::Above).map_err(edit)?
        };
        if first == 0 && last == n - 1 {
            return Ok(None);
        }
        let kept = knots.knots().get(first..=last + p + 1).ok_or(PIECES)?;
        let cut = KnotVector::new(p, kept.to_vec()).map_err(edit)?;
        let lines = first..last + 1;
        let points = self.points().slab(axis, lines.clone()).ok_or(PIECES)?;
        let rational = match self.weights().zip(self.weighted_points()) {
            None => None,
            Some((w, wp)) => Some((
                w.slab(axis, lines.clone()).ok_or(PIECES)?,
                wp.slab(axis, lines).ok_or(PIECES)?,
            )),
        };
        let (u, v) = match axis {
            ParamAxis::U => (cut, self.knot_vector(ParamAxis::V).clone()),
            ParamAxis::V => (self.knot_vector(ParamAxis::U).clone(), cut),
        };
        Ok(Some(Self::from_valid_parts(u, v, points, rational)))
    }

    /// The same surface with u and v exchanged, `S'(v, u) = S(u, v)` exactly (the pin's
    /// `swap_uv`): the knot vectors swap and the net is transposed. The normal flips.
    #[must_use]
    pub fn swapped(&self) -> Self {
        let rational = self
            .weights()
            .zip(self.weighted_points())
            .map(|(w, wp)| (w.transposed(), wp.transposed()));
        Self::from_valid_parts(
            self.knot_vector(ParamAxis::V).clone(),
            self.knot_vector(ParamAxis::U).clone(),
            self.points().transposed(),
            rational,
        )
        .with_periods_of([self.period(ParamAxis::V), self.period(ParamAxis::U)])
    }

    /// The same surface turned so that its side `side` is the side `u = u_min`, its first
    /// row of control points that side's and the rows counting away from it: `u_max` is
    /// [`Self::reversed`] along u, `v_min` [`Self::swapped`], `v_max` swapped then reversed
    /// along u. Exact: no value rounds. [`Self::unturned`] turns it back bit for bit.
    #[must_use]
    pub fn turned(&self, side: Boundary) -> Self {
        match side {
            Boundary::UMin => self.clone(),
            Boundary::UMax => self.reversed(ParamAxis::U),
            Boundary::VMin => self.swapped(),
            Boundary::VMax => self.swapped().reversed(ParamAxis::U),
        }
    }

    /// [`Self::turned`] undone: the surface a turned one (edited or not) came from.
    #[must_use]
    pub fn unturned(&self, side: Boundary) -> Self {
        match side {
            Boundary::UMin => self.clone(),
            Boundary::UMax => self.reversed(ParamAxis::U),
            Boundary::VMin => self.swapped(),
            Boundary::VMax => self.reversed(ParamAxis::U).swapped(),
        }
    }

    /// The surfaces `N` edits of the lines along `axis` give: the lines as
    /// [`CompatibleCurves`], edited together.
    pub(crate) fn edit_lines<const N: usize>(
        &self,
        axis: ParamAxis,
        edit: impl Fn(
            &CompatibleCurves<D>,
        ) -> core::result::Result<[CompatibleCurves<D>; N], NurbsError>,
    ) -> Result<[Self; N]> {
        let edited =
            edit(&self.lines(axis)?).map_err(|cause| NurbsSurfaceError::Edit { axis, cause })?;
        let mut out = Vec::with_capacity(N);
        for lines in edited {
            out.push(self.with_lines(axis, lines)?);
        }
        out.try_into().map_err(|_| PIECES)
    }

    /// The lines of the net along `axis` (the rows along v, the columns along u) as curves.
    pub(crate) fn lines(&self, axis: ParamAxis) -> Result<CompatibleCurves<D>> {
        let knots = self.knot_vector(axis).clone();
        let count = match axis {
            ParamAxis::U => self.points().ncols(),
            ParamAxis::V => self.points().nrows(),
        };
        match (self.weighted_points(), self.weights()) {
            (Some(wp), Some(w)) => CompatibleCurves::from_homogeneous(
                knots,
                count,
                line_values(wp, axis),
                line_values(w, axis),
            ),
            _ => CompatibleCurves::new(knots, count, line_values(self.points(), axis), None),
        }
        .map_err(|_| LINE)
    }

    /// This surface with its lines along `axis` replaced by `lines` (the knots of the other
    /// direction kept).
    pub(crate) fn with_lines(&self, axis: ParamAxis, lines: CompatibleCurves<D>) -> Result<Self> {
        let count = lines.count();
        let (knots, points, rational) = lines.into_parts();
        let n = knots.point_count();
        let points = line_net(count, n, points, axis)?;
        let rational = match rational {
            None => None,
            Some(h) => Some((
                line_net(count, n, h.weights, axis)?,
                line_net(count, n, h.weighted, axis)?,
            )),
        };
        let (u, v) = match axis {
            ParamAxis::U => (knots, self.knot_vector(ParamAxis::V).clone()),
            ParamAxis::V => (self.knot_vector(ParamAxis::U).clone(), knots),
        };
        Ok(Self::from_valid_parts(u, v, points, rational))
    }
}

impl NurbsSurface<3> {
    /// The surface mapped by the affine map `a`, `S'(u, v) = a(S(u, v))` (the pin's
    /// `Surface::transform`): each control point mapped, the weights and knots kept. A
    /// NURBS surface is an affine combination of its control points, so this is the mapped
    /// surface exactly, up to one rounding of each mapped point; the normal flips when `a`
    /// reverses orientation. The parameters are the same, so a period
    /// ([`NurbsSurface::with_period`]) is kept.
    ///
    /// Affine only: under a projective map the control points do not map the surface (the
    /// homogeneous points must be mapped, and the weights change). The pin takes a 4 × 4
    /// matrix and divides each mapped point by its own projective row, which is wrong for a
    /// projective matrix (21 §N, `bug:perspective-derivatives-wrong`).
    ///
    /// Errs with [`NurbsSurfaceError::AffineNotFinite`] (`Refused`) for a matrix with an
    /// infinite or NaN coefficient, and [`NurbsSurfaceError::Overflow`] (`Unsupported`)
    /// where a mapped point or its homogeneous point overflows.
    pub fn transformed(&self, a: &Affine) -> Result<Self> {
        if !a.is_finite() {
            return Err(NurbsSurfaceError::AffineNotFinite);
        }
        let points = self.points().map(|&[x, y, z]| {
            let q = a.apply(Point3::new(x, y, z));
            [q.x, q.y, q.z]
        });
        let not_finite = |p: &[f64; 3]| p.iter().any(|x| !x.is_finite());
        if let Some((row, col, _)) = points.find(not_finite) {
            return Err(NurbsSurfaceError::Overflow(NetCause::NotFinite {
                row,
                col,
            }));
        }
        let rational = match self.weights() {
            None => None,
            Some(w) => {
                let weighted = points.zip_map(w, |p, &w| p.map(|x| x * w));
                if let Some((row, col, _)) = weighted.find(not_finite) {
                    return Err(NurbsSurfaceError::Overflow(NetCause::WeightedNotFinite {
                        row,
                        col,
                    }));
                }
                Some((w.clone(), weighted))
            }
        };
        Ok(Self::from_valid_parts(
            self.knot_vector(ParamAxis::U).clone(),
            self.knot_vector(ParamAxis::V).clone(),
            points,
            rational,
        )
        .with_periods_of(self.periods()))
    }
}

/// The values of `net` line after line along `axis`: its rows along v, its columns along u.
fn line_values<P: Clone>(net: &Net<P>, axis: ParamAxis) -> Vec<P> {
    match axis {
        ParamAxis::U => net.transposed().into_points(),
        ParamAxis::V => net.points().to_vec(),
    }
}

/// The net of `count` lines of `n` values each along `axis`, given line after line.
fn line_net<P: Clone>(count: usize, n: usize, values: Vec<P>, axis: ParamAxis) -> Result<Net<P>> {
    let lines = Net::new(count, n, values).map_err(|_| PIECES)?;
    Ok(match axis {
        ParamAxis::U => lines.transposed(),
        ParamAxis::V => lines,
    })
}

/// The net with its lines along `axis` reversed.
fn flip<P: Clone>(net: &Net<P>, axis: ParamAxis) -> Net<P> {
    match axis {
        ParamAxis::U => net.rows_reversed(),
        ParamAxis::V => net.columns_reversed(),
    }
}

impl NurbsSurface<3> {
    /// This surface with runs of its cubic spans along `axis` merged, where the merged surface
    /// stays within `tolerance` of this one at every parameter
    /// ([`CompatibleCurves::coarsened`]): `None` where `axis` is not cubic or no two spans merge.
    /// Over the same domain; no period is recorded.
    #[must_use]
    pub fn coarsened(&self, axis: ParamAxis, tolerance: f64) -> Option<Coarse<Self>> {
        let other = match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        if self.degree(axis) != 3 || self.knot_vector(axis).span_count() < 2 {
            return None;
        }
        let lines = self.lines(axis).ok()?;
        let c = lines.coarsened(Some(self.knot_vector(other)), tolerance)?;
        Some(Coarse {
            shape: self.with_lines(axis, c.shape).ok()?,
            gap: c.gap,
            slope: c.slope,
            across: c.across,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::hash::Rng;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_testkit::data::SurfaceData;
    use scx_testkit::nurbs::{self as tk, Side};
    use scx_testkit::sample::{self, Knots, Spec, Weights};

    const AXES: [ParamAxis; 2] = [ParamAxis::U, ParamAxis::V];
    const ABOVE: (Side, Side) = (Side::Above, Side::Above);

    /// The first interior knot repeated `p + 1` times.
    fn has_break_in(p: usize, knots: &[f64]) -> bool {
        knots
            .iter()
            .filter(|&&k| k > 0.0 && k < 1.0)
            .any(|&k| knots.iter().filter(|&&x| x == k).count() > p)
    }

    fn has_break(d: &SurfaceData<3>) -> bool {
        has_break_in(d.degrees.0, &d.knots_u) || has_break_in(d.degrees.1, &d.knots_v)
    }

    /// Random surfaces without breaks, of every knot and weight kind; degrees 1 to 3 and 9.
    fn surfaces(seed: u64) -> Vec<SurfaceData<3>> {
        let mut rng = Rng::new(seed);
        let mut out = Vec::new();
        for (pu, pv) in [(1, 2), (2, 3), (3, 1), (9, 2)] {
            for knots in [Knots::Uniform, Knots::Clustered, Knots::Multiple] {
                for weights in [Weights::Unit, Weights::Moderate, Weights::NearZero] {
                    let spec = |degree| Spec {
                        degree,
                        count: degree + 3,
                        knots,
                    };
                    out.push(sample::surface(&mut rng, (spec(pu), spec(pv)), weights));
                }
            }
        }
        out.retain(|d| !has_break(d));
        out
    }

    fn build(d: &SurfaceData<3>) -> NurbsSurface<3> {
        let u = KnotVector::new(d.degrees.0, d.knots_u.clone()).unwrap();
        let v = KnotVector::new(d.degrees.1, d.knots_v.clone()).unwrap();
        let (rows, cols) = (u.point_count(), v.point_count());
        let points = Net::new(rows, cols, d.points.clone()).unwrap();
        let weights = d.weights.clone().map(|w| Net::new(rows, cols, w).unwrap());
        NurbsSurface::new(u, v, points, weights).unwrap()
    }

    /// The exact surface our stored form denotes: the homogeneous points as stored.
    fn exact(s: &NurbsSurface<3>) -> tk::Surface<3> {
        let degrees = (s.degree(ParamAxis::U), s.degree(ParamAxis::V));
        let (ku, kv) = (s.knots(ParamAxis::U), s.knots(ParamAxis::V));
        match (s.weighted_points(), s.weights()) {
            (Some(wp), Some(w)) => {
                tk::Surface::from_homogeneous(degrees, ku, kv, wp.points(), w.points())
            }
            _ => tk::Surface::new(degrees, ku, kv, s.points().points(), None),
        }
        .unwrap()
    }

    /// `|got - want| <= tol (1 + |want|)` for every coordinate.
    fn close(got: &[f64; 3], want: &[f64; 3], tol: f64) -> bool {
        got.iter()
            .zip(want)
            .all(|(g, w)| (g - w).abs() <= tol * (1.0 + w.abs()))
    }

    /// Our edit has the exact edit's knots, and its points within `tol`: for a rational
    /// surface the homogeneous points `(w P, w)`, relative to the largest weight. (A point
    /// whose weight is many orders below its neighbours' is ill-conditioned, as its share
    /// of the surface is small: `P = w P / w` amplifies the rounding of the combination.)
    fn matches(got: &NurbsSurface<3>, want: &SurfaceData<3>, tol: f64, what: &str) {
        assert_eq!(got.knots(ParamAxis::U), want.knots_u.as_slice(), "{what}");
        assert_eq!(got.knots(ParamAxis::V), want.knots_v.as_slice(), "{what}");
        match (got.weighted_points(), got.weights(), &want.weights) {
            (Some(gwp), Some(gw), Some(w)) => {
                let scale = w.iter().fold(0.0_f64, |m, &x| m.max(x));
                let homogeneous = want.points.iter().zip(w);
                for ((gp, gw), (p, w)) in gwp.points().iter().zip(gw.points()).zip(homogeneous) {
                    let wp = p.map(|x| x * w);
                    let ok = gp
                        .iter()
                        .zip(&wp)
                        .all(|(g, x)| (g - x).abs() <= tol * scale)
                        && (gw - w).abs() <= tol * scale;
                    assert!(ok, "{what}: {gp:?} {gw} vs {wp:?} {w}");
                }
            }
            (None, None, None) => {
                for (g, w) in got.points().points().iter().zip(&want.points) {
                    assert!(close(g, w, tol), "{what}: {g:?} vs {w:?}");
                }
            }
            (_, g, w) => panic!("{what}: weights {g:?} vs {w:?}"),
        }
    }

    /// `edited` is `original` at a few parameters spread over its domain (evaluated exactly
    /// from each stored form).
    fn same_surface(edited: &NurbsSurface<3>, original: &tk::Surface<3>, tol: f64, what: &str) {
        let e = exact(edited);
        let ((u0, u1), (v0, v1)) = e.domain();
        for (fu, fv) in [(0.0, 0.0), (0.3, 1.0), (0.71, 0.45), (1.0, 0.8)] {
            let uv = (u0 + fu * (u1 - u0), v0 + fv * (v1 - v0));
            let got = e.point(uv, ABOVE).unwrap().rounded;
            let want = original.point(uv, ABOVE).unwrap().rounded;
            assert!(
                close(&got, &want, tol),
                "{what} at {uv:?}: {got:?} vs {want:?}"
            );
        }
    }

    /// The parameters `t` of `axis` to edit at: inside the domain, and a knot when there
    /// is an interior one.
    fn parameters(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<f64> {
        let mut out = vec![0.37];
        out.extend(s.knots(axis).iter().copied().find(|&k| k > 0.0 && k < 1.0));
        out
    }

    fn exact_edit<T>(
        axis: ParamAxis,
        u: impl FnOnce() -> core::result::Result<T, tk::Error>,
        v: impl FnOnce() -> core::result::Result<T, tk::Error>,
    ) -> T {
        match axis {
            ParamAxis::U => u(),
            ParamAxis::V => v(),
        }
        .unwrap()
    }

    /// The pin's `assembly::clamped_lines`: a surface unclamped at both ends of both directions
    /// (a periodic one written with uniform knots, and a quadratic one on knots spread past
    /// its domain), rational or not, is clamped on the same domain and is the same surface
    /// there; a clamped surface comes back as it is.
    #[test]
    fn clamping_keeps_the_surface_on_its_domain() {
        let u = KnotVector::new(3, (-3..8).map(f64::from).collect()).unwrap();
        let v = KnotVector::new(2, vec![-1.0, -0.5, 0.0, 1.0, 1.5, 2.0]).unwrap();
        let (rows, cols) = (u.point_count(), v.point_count());
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let (x, y) = (i as f64, j as f64);
                points.push([x + 0.3 * y, 0.1 * x * y + y, 0.05 * x * x - 0.2 * y]);
                weights.push(1.0 + 0.25 * ((i + 2 * j) % 3) as f64);
            }
        }
        let net = Net::new(rows, cols, points).unwrap();
        for w in [None, Some(Net::new(rows, cols, weights).unwrap())] {
            let s = NurbsSurface::new(u.clone(), v.clone(), net.clone(), w).unwrap();
            let c = s.clamped().unwrap();
            for axis in AXES {
                assert!(c.knot_vector(axis).is_clamped());
                assert_eq!(c.knot_vector(axis).ends(), s.knot_vector(axis).ends());
            }
            same_surface(&c, &exact(&s), 1e-12, "clamped");
            assert_eq!(c.clamped().unwrap(), c);
        }
    }

    #[test]
    fn insertion_is_the_exact_insertion() {
        let mut edits = 0;
        // Degree 9 is the exact references' slow case; elevation covers it.
        for d in surfaces(1).iter().filter(|d| d.degrees.0 < 9) {
            let (s, truth) = (build(d), d.exact().unwrap());
            for axis in AXES {
                for t in parameters(&s, axis) {
                    let p = s.degree(axis);
                    let times = p - s.knot_vector(axis).multiplicity(t).min(p);
                    if times == 0 {
                        continue;
                    }
                    let i = s.insert_knot(axis, t, times).unwrap();
                    let want = exact_edit(
                        axis,
                        || truth.insert_knot_u(t, times),
                        || truth.insert_knot_v(t, times),
                    );
                    let what = format!("{s} insert {t} ×{times} along {axis}");
                    matches(&i, &want.rounded(), 1e-13, &what);
                    same_surface(&i, &truth, 1e-12, &what);
                    edits += 1;
                }
            }
        }
        assert!(edits > 20, "{edits}");
    }

    #[test]
    fn split_pieces_are_the_exact_pieces() {
        let mut edits = 0;
        for d in surfaces(2).iter().filter(|d| d.degrees.0 < 9).step_by(2) {
            let (s, truth) = (build(d), d.exact().unwrap());
            for axis in AXES {
                for t in parameters(&s, axis) {
                    let (l, r) = s.split(axis, t).unwrap();
                    let (wl, wr) = exact_edit(axis, || truth.split_u(t), || truth.split_v(t));
                    let what = format!("{s} split at {t} along {axis}");
                    matches(&l, &wl.rounded(), 1e-13, &what);
                    matches(&r, &wr.rounded(), 1e-13, &what);
                    same_surface(&l, &truth, 1e-12, &what);
                    same_surface(&r, &truth, 1e-12, &what);
                    edits += 1;
                }
            }
        }
        assert!(edits > 20, "{edits}");
    }

    /// The piece over `[lo, hi]` by splits, on the whole surface or on its spans there.
    fn cut(s: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> NurbsSurface<3> {
        let (low, high) = s.knot_vector(axis).ends();
        let mut c = s.clone();
        if lo > low {
            c = c.split(axis, lo).unwrap().1;
        }
        if hi < high {
            c = c.split(axis, hi).unwrap().0;
        }
        c
    }

    /// Splitting a surface's spans over `[lo, hi]` is splitting the whole surface, bit for
    /// bit: ends at the domain's, at knots (repeated or not) and between them.
    #[test]
    fn spans_split_as_the_whole_surface() {
        let mut edits = 0;
        for d in surfaces(5) {
            let s = build(&d);
            for axis in AXES {
                let (low, high) = s.knot_vector(axis).ends();
                let mut at: Vec<f64> = s.knots(axis).to_vec();
                at.extend([0.37, 0.61, 0.123, 0.999]);
                at.sort_by(f64::total_cmp);
                at.dedup();
                for &lo in &at {
                    for &hi in at.iter().filter(|&&hi| lo < hi && low <= lo && hi <= high) {
                        let piece = s.spans(axis, lo, hi).unwrap().unwrap_or_else(|| s.clone());
                        assert_eq!(
                            cut(&piece, axis, lo, hi),
                            cut(&s, axis, lo, hi),
                            "{s} {axis} [{lo}, {hi}]"
                        );
                        edits += 1;
                    }
                }
            }
            assert!(s.spans(ParamAxis::U, 0.5, 0.5).is_err());
            assert!(s.spans(ParamAxis::V, f64::NAN, 0.5).is_err());
        }
        assert!(edits > 500, "{edits}");
    }

    /// Near-coincident knots among them (the curve elevation's knot removal no longer
    /// loses them).
    #[test]
    fn elevation_is_the_exact_elevation() {
        let mut edits = 0;
        for d in surfaces(3).iter().step_by(4) {
            let (s, truth) = (build(d), d.exact().unwrap());
            for axis in AXES {
                let e = s.elevate(axis, 1).unwrap();
                assert_eq!(e.degree(axis), s.degree(axis) + 1);
                let want = exact_edit(axis, || truth.elevate_u(1), || truth.elevate_v(1));
                let what = format!("{s} elevated along {axis}");
                let tol = 1e-12;
                matches(&e, &want.rounded(), tol, &what);
                same_surface(&e, &truth, tol, &what);
                edits += 1;
            }
        }
        assert!(edits > 8, "{edits}");
    }

    #[test]
    fn zero_edits_are_copies() {
        for d in surfaces(4).iter().step_by(5) {
            let s = build(d);
            for axis in AXES {
                assert_eq!(s.insert_knot(axis, 0.37, 0).unwrap(), s);
                assert_eq!(s.elevate(axis, 0).unwrap(), s);
                // still checked
                assert!(s.insert_knot(axis, 1.5, 0).is_err());
            }
        }
    }

    /// Negation is exact, so the reversed surface is the original exactly:
    /// `S'(-u, v) = S(u, v)` in rationals, from the other side of a break.
    #[test]
    fn reversal_negates_the_parameter_exactly() {
        let mut checked = 0;
        for d in surfaces(5).into_iter().step_by(2) {
            let s = build(&d);
            let truth = exact(&s);
            for axis in AXES {
                let r = s.reversed(axis);
                let d = s.domain();
                let want_domain = match axis {
                    ParamAxis::U => d.with_x_interval(d.x_interval().negated()),
                    ParamAxis::V => d.with_y_interval(d.y_interval().negated()),
                };
                assert!(r.domain().are_same(&want_domain));
                let negated: Vec<f64> = s.knots(axis).iter().rev().map(|k| -k).collect();
                assert_eq!(r.knots(axis), negated);
                assert_eq!(r.reversed(axis), s, "reversed twice");
                let er = exact(&r);
                for (fu, fv) in [(0.0, 0.0), (0.25, 0.5), (0.671_875, 1.0), (1.0, 0.125)] {
                    let (flipped, side) = match axis {
                        ParamAxis::U => ((-fu, fv), (Side::Below, Side::Above)),
                        ParamAxis::V => ((fu, -fv), (Side::Above, Side::Below)),
                    };
                    let got = er.point(flipped, ABOVE).unwrap();
                    let want = truth.point((fu, fv), side).unwrap();
                    assert_eq!(got.exact, want.exact, "{s} reversed along {axis}");
                }
            }
            checked += 1;
        }
        assert!(checked > 8, "{checked}");
    }

    /// The knots that had no reflected double form (a knot an ulp from the end, or
    /// `a + b` past the largest double) negate exactly.
    #[test]
    fn reversal_is_total() {
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        for (knots, n) in [
            (vec![0.0, 0.0, 1e-17, 1.0, 1.0], 3),
            (vec![1e308, 1e308, 1.5e308, 1.5e308], 2),
            (vec![-1.0, -0.5, 0.0, 0.3, 1.0, 1.25, 2.5], 4),
        ] {
            let degree = if n == 4 { 2 } else { 1 };
            let u = KnotVector::new(degree, knots.clone()).unwrap();
            let pts = (0..2 * n)
                .map(|k| [f64::from(k as u8), 0.5, -1.0])
                .collect();
            let s = NurbsSurface::new(u, v.clone(), Net::new(n, 2, pts).unwrap(), None).unwrap();
            let r = s.reversed(ParamAxis::U);
            let want: Vec<f64> = knots.iter().rev().map(|k| -k).collect();
            assert_eq!(r.knots(ParamAxis::U), want);
            assert_eq!(r.domain().x_interval(), s.domain().x_interval().negated());
            assert_eq!(r.reversed(ParamAxis::U), s);
        }
    }

    #[test]
    fn swapping_is_exact() {
        for d in surfaces(6).iter().step_by(4) {
            let s = build(d);
            let w = s.swapped();
            assert_eq!(w.swapped(), s);
            assert_eq!(w.knots(ParamAxis::U), s.knots(ParamAxis::V));
            assert_eq!(w.knots(ParamAxis::V), s.knots(ParamAxis::U));
            let (e, ew) = (exact(&s), exact(&w));
            for uv in [(0.0, 0.0), (0.3, 0.8), (1.0, 0.45)] {
                assert_eq!(
                    ew.point((uv.1, uv.0), ABOVE).unwrap().exact,
                    e.point(uv, ABOVE).unwrap().exact,
                    "{s}"
                );
            }
        }
    }

    #[test]
    fn transform_maps_the_surface() {
        let a =
            Affine::rotation(Point3::new(0.5, -1.0, 2.0), Vec3::new(1.0, 2.0, -0.5), 0.7).unwrap();
        let shear = Affine::from_axes(
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(0.5, 1.0, 0.0),
            Vec3::new(0.0, -0.25, 3.0),
            Point3::new(1.0, 2.0, 3.0),
        );
        for d in surfaces(7).iter().step_by(4) {
            let s = build(d);
            assert_eq!(s.transformed(&Affine::IDENTITY).unwrap(), s);
            let e = exact(&s);
            for m in [a, shear] {
                let t = s.transformed(&m).unwrap();
                assert_eq!(t.weights(), s.weights());
                let et = exact(&t);
                for uv in [(0.0, 0.0), (0.3, 0.8), (1.0, 0.45)] {
                    let [x, y, z] = e.point(uv, ABOVE).unwrap().rounded;
                    let q = m.apply(Point3::new(x, y, z));
                    let got = et.point(uv, ABOVE).unwrap().rounded;
                    assert!(close(&got, &[q.x, q.y, q.z], 1e-13), "{s} at {uv:?}");
                }
            }
        }
    }

    #[test]
    fn transform_errors() {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, vec![[1e300, 0.0, 0.0]; 4]).unwrap();
        let w = Some(Net::new(2, 2, vec![1.0, 1.0, 1.0, 4.0]).unwrap());
        let s = NurbsSurface::new(u.clone(), u, net, w).unwrap();
        let nan = Affine::translation(Vec3::new(f64::NAN, 0.0, 0.0));
        assert_eq!(s.transformed(&nan), Err(NurbsSurfaceError::AffineNotFinite));
        let big = Affine::from_axes(
            Vec3::new(1e8, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
        );
        assert_eq!(
            s.transformed(&big),
            Err(NurbsSurfaceError::Overflow(NetCause::WeightedNotFinite {
                row: 1,
                col: 1
            }))
        );
        let shifted = Affine::translation(Vec3::new(f64::MAX, 0.0, 0.0));
        let e = s.transformed(&shifted).unwrap_err();
        assert_eq!(
            e,
            NurbsSurfaceError::Overflow(NetCause::NotFinite { row: 0, col: 0 })
        );
        assert_eq!(e.kind(), ErrorKind::Unsupported);
    }

    #[test]
    fn edit_errors_carry_the_curve_cause() {
        let d = &surfaces(8)[0];
        let s = build(d);
        let kinds = |r: Result<NurbsSurface<3>>| r.map(|_| ()).map_err(|e| e.kind());
        for axis in AXES {
            let e = s.insert_knot(axis, 1.5, 1).unwrap_err();
            assert!(
                matches!(e, NurbsSurfaceError::Edit { axis: a, cause: NurbsError::ParameterOutside { .. } } if a == axis),
                "{e:?}"
            );
            assert_eq!(e.kind(), ErrorKind::Refused);
            let p = s.degree(axis);
            assert_eq!(
                kinds(s.insert_knot(axis, 0.37, p + 1)),
                Err(ErrorKind::Refused)
            );
            assert_eq!(kinds(s.elevate(axis, 40)), Err(ErrorKind::Exhausted));
            assert_eq!(
                s.split(axis, 0.0).map(|_| ()).map_err(|e| e.kind()),
                Err(ErrorKind::Refused)
            );
            assert_eq!(
                s.split(axis, f64::NAN).map(|_| ()).map_err(|e| e.kind()),
                Err(ErrorKind::Refused)
            );
        }
        let unclamped = KnotVector::new(1, vec![-1.0, 0.0, 1.0, 2.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(
            unclamped,
            v,
            Net::new(2, 2, vec![[0.0; 3]; 4]).unwrap(),
            None,
        )
        .unwrap();
        assert_eq!(
            s.elevate(ParamAxis::U, 1),
            Err(NurbsSurfaceError::Edit {
                axis: ParamAxis::U,
                cause: NurbsError::Unclamped
            })
        );
        assert!(s.elevate(ParamAxis::V, 1).is_ok());
    }

    /// A net of 40 uneven spans each way with triple knots: in `u` and then in `v` the Hermite
    /// cubics of a smooth homogeneous surface, whose derivative along `u` jumps by `corner` at
    /// the 13th break of `u`.
    fn marched(rational: bool, corner: f64) -> NurbsSurface<3> {
        // The surface's value, and its partials by `u`, `v` and both.
        let at = |u: f64, v: f64, past: bool| -> [[f64; 4]; 4] {
            let (cu, su) = (fmath::cos(u), fmath::sin(u));
            let (cv, sv) = (fmath::cos(v), fmath::sin(v));
            let tilt = if past { corner } else { 0.0 };
            let bend = if rational { 0.2 } else { 0.0 };
            let w = [
                1.0 + bend * su * cv,
                bend * cu * cv,
                -bend * su * sv,
                -bend * cu * sv,
            ];
            let p = [
                [5.0 * cu, 5.0 * su, 3.0 * sv + u],
                [-5.0 * su, 5.0 * cu, 1.0 + tilt],
                [0.0, 0.0, 3.0 * cv],
                [0.0; 3],
            ];
            let by = |k: usize| -> [f64; 4] {
                [
                    p[0][k] * w[0],
                    p[1][k] * w[0] + p[0][k] * w[1],
                    p[2][k] * w[0] + p[0][k] * w[2],
                    p[3][k] * w[0] + p[1][k] * w[2] + p[2][k] * w[1] + p[0][k] * w[3],
                ]
            };
            let xyz = [by(0), by(1), by(2)];
            core::array::from_fn(|d| [xyz[0][d], xyz[1][d], xyz[2][d], w[d]])
        };
        let mut rng = Rng::new(3);
        let mut breaks = || {
            let mut out = vec![0.0];
            for i in 0..40 {
                let step = if i % 11 == 5 {
                    1e-7
                } else {
                    0.3 + rng.next_f64()
                };
                out.push(out[i] + step);
            }
            let end = out[40];
            out.iter().map(|t| 1.5 * t / end).collect::<Vec<f64>>()
        };
        let (us, vs) = (breaks(), breaks());
        let knots = |b: &[f64]| {
            let inner = b.iter().flat_map(|&t| [t; 3]);
            let k: Vec<f64> = [b[0]].into_iter().chain(inner).chain([b[40]]).collect();
            KnotVector::new(3, k).unwrap()
        };
        // Bezier point `i` of the line: its break, and a third of the step to the next or last.
        let place = |b: &[f64], i: usize| -> (usize, f64) {
            let k = (i + 1) / 3;
            match i % 3 {
                0 => (k, 0.0),
                1 => (i / 3, (b[i / 3 + 1] - b[i / 3]) / 3.0),
                _ => (k, (b[k - 1] - b[k]) / 3.0),
            }
        };
        let mut points = Vec::new();
        for i in 0..=120 {
            let (a, h) = place(&us, i);
            for j in 0..=120 {
                let (b, k) = place(&vs, j);
                let d = at(us[a], vs[b], a == 13 && i % 3 == 1);
                points.push(core::array::from_fn::<f64, 4, _>(|c| {
                    d[0][c] + h * d[1][c] + k * d[2][c] + h * k * d[3][c]
                }));
            }
        }
        let xyz = points
            .iter()
            .map(|p| [p[0] / p[3], p[1] / p[3], p[2] / p[3]]);
        let net = Net::new(121, 121, xyz.collect()).unwrap();
        let w =
            rational.then(|| Net::new(121, 121, points.iter().map(|p| p[3]).collect()).unwrap());
        NurbsSurface::new(knots(&us), knots(&vs), net, w).unwrap()
    }

    /// The largest distance between `a` and `b`, and between their first partials along each
    /// axis, at the same parameters: at every pair of breaks of `a` and inside every piece, from
    /// all four sides.
    fn apart(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> [f64; 3] {
        const SIDES: [Approach; 2] = [Approach::Above, Approach::Below];
        let at = |axis| -> Vec<f64> {
            let b: Vec<f64> = a.knot_vector(axis).breakpoints().map(|(k, _)| k).collect();
            let mid = b
                .windows(2)
                .flat_map(|w| [0.21, 0.5].map(|s| w[0] + s * (w[1] - w[0])));
            b.iter().copied().chain(mid).collect()
        };
        let (us, vs) = (at(ParamAxis::U), at(ParamAxis::V));
        let mut most = [0.0_f64; 3];
        for &u in &us {
            for &v in &vs {
                for side in [0, 1, 2, 3].map(|i| [SIDES[i % 2], SIDES[i / 2]]) {
                    let (p, q) = (a.jet::<1>([u, v], side), b.jet::<1>([u, v], side));
                    let (p, q) = (p.unwrap(), q.unwrap());
                    for (m, (i, j)) in most.iter_mut().zip([(0, 0), (1, 0), (0, 1)]) {
                        let (p, q) = (p.get(i, j).unwrap(), q.get(i, j).unwrap());
                        let d: f64 = p.iter().zip(q).map(|(p, q)| (p - q) * (p - q)).sum();
                        *m = m.max(d.sqrt());
                    }
                }
            }
        }
        most
    }

    /// Merged along `u`, along `v` and along both, a surface is as near as the bounds say at
    /// every parameter, on the knot lines of both and where they cross too.
    #[test]
    fn a_merged_surface_is_as_near_as_it_says() {
        for rational in [false, true] {
            let s = marched(rational, 0.0);
            for tolerance in [1e-2, 1e-4] {
                let by_u = s.coarsened(ParamAxis::U, tolerance).unwrap();
                let by_v = s.coarsened(ParamAxis::V, tolerance).unwrap();
                let both = by_u.shape.coarsened(ParamAxis::V, tolerance).unwrap();
                let total = [
                    by_u.gap + both.gap,
                    by_u.slope + both.across,
                    by_u.across + both.slope,
                ];
                for (m, bound) in [
                    (&by_u.shape, [by_u.gap, by_u.slope, by_u.across]),
                    (&by_v.shape, [by_v.gap, by_v.across, by_v.slope]),
                    (&both.shape, total),
                ] {
                    let got = apart(&s, m);
                    assert!(
                        got.iter().zip(bound).all(|(g, b)| *g <= b),
                        "{got:?} {bound:?}"
                    );
                    assert!(bound[0] <= 2.0 * tolerance);
                }
                for axis in AXES {
                    let spans = both.shape.knot_vector(axis).span_count();
                    assert!(spans <= 8, "{spans}");
                }
            }
        }
    }

    /// A crease along a knot line of `u` stays while the lines beside it and across it go.
    #[test]
    fn a_crease_stays_a_knot_line() {
        let s = marched(true, 0.5);
        let crease = s.knot_vector(ParamAxis::U).breakpoints().nth(13).unwrap();
        let m = s.coarsened(ParamAxis::U, 1e-4).unwrap().shape;
        let knots = m.knot_vector(ParamAxis::U);
        assert!(knots.breakpoints().any(|k| k == crease));
        assert!(knots.span_count() <= 12);
    }
}
