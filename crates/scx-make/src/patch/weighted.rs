// Written for solidcorex. Apache-2.0.
//! A network held on both families (#23840, row `PT37d`): each held field's residual over its
//! coarse part, added with a Gregory weight and fitted as one cubic tensor spline (the pin's
//! `network::Weighted`, `fit_weighted` and their helpers).
//!
//! **The terms.** Where held curves of both families meet, the Boolean sum is built from the
//! fields' coarse parts (their values at the crossings and the corners' twists, interpolated
//! by the operator across), so the two families agree at the corners. Each field's residual
//! `rho`, the field less its coarse part (zero at every crossing), is added back as
//! `W(s, t) = beta(t) rho(s) a(s)^2 / (a(s)^2 + b(t)^2)` (J. A. Gregory, "Smooth interpolation
//! without twist constraints", 1974; R. E. Barnhill and J. A. Gregory, 1975): `s` along the
//! field's curve, `t` across it, `beta` the operator across's basis for the field's derivative
//! (zero at every curve across, slope 1 at the field's own), `a` the product of the distances
//! to the held curves crossing the field's curve, `b` the same over the held curves of its own
//! family. The two families' weights add to 1, so the coarse parts' twists cancel from the
//! surface; each weight is 1 along its own curve and 0 along a held curve crossing it, and the
//! squares keep the other family's term out of the second derivative across (the pin's module
//! docs on `Weighted`). Everything is homogeneous (`[w x, w y, w z, w]`), as the fields are.
//!
//! **The fit** (the pin's `fit_weighted`): the sum of the terms is interpolated by the complete
//! cubic spline (values at the breaks, first derivatives at the ends; tensor product), on the
//! breaks of the held fits, the crossing parameters and the operators' knots, graded toward
//! each corner to the cell `tol_der / (CORNER_PEAK |rho'|)`. It is checked at [`SAMPLES`] of
//! every cell: value against the fit tolerance, first derivatives against the fields'. A cell
//! out of tolerance is split in the directions its misfit comes from and the sum fitted again;
//! past [`MAX_SPANS`] more breaks a direction, or a split that adds no break, is
//! [`PatchUnsupported::CornerFit`] naming the corner nearest the worst cell. The breaks include
//! every crossing parameter, so the fit is zero on every curve of the network.
//!
//! | pin | scx |
//! |---|---|
//! | `network::Weighted` (`along`, `across`, `partial`), `AlongField`, `AcrossField` | [`Weighted`] whole, the fields evaluated as curves |
//! | `network::distance_product`, `squared` | `distance_product`, `squared` whole |
//! | `network::Corner` | [`Corner`] whole |
//! | `network::breaks_of`, `add_breaks`, `graded`, `samples` | `breaks_of`, `add_breaks`, `graded`, `samples` whole |
//! | `network::TermGrid` (`new`, `sum`) | `TermGrid` whole |
//! | `network::fit_weighted` | [`fit_weighted`] whole |
//! | `network::embed_net` | not needed: the fit is a surface of its own, made compatible with the sum's |
//! | `geom::spline_space::Interpolant::complete` | `complete`: [`interpolate_on`] with the end derivatives |
//! | `geom::spline_space::tensor_fit` | `tensor_complete` (the complete interpolant only) |
//! | `geom::spline_space::contract` | replaced by evaluating the fitted net's curves |

use scx_num::budget::Stop;
use scx_nurbs::fit::{End, interpolate_on};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::across::{BREAK_GAP, MAX_SPANS, SAMPLES};
use super::{H, PatchError, PatchUnsupported, defect};

/// The peak of the cubic spline that is 0 at every break with slope 1 at an end, relative to
/// the end cell's width (the pin's `CORNER_PEAK`): the corner's misfit of a cross derivative
/// is at most this times the other field's residual slope times the cell.
pub(super) const CORNER_PEAK: f64 = 0.171;

/// One field's residual with its Gregory weight (module docs).
pub(super) struct Weighted {
    /// The field's curve runs along u (a u-curve's field); else along v.
    pub along_u: bool,
    /// The operator across's basis for the field's derivative, on `[0, 1]`.
    pub beta: NurbsCurve<1>,
    /// The field and its coarse part, along its curve on `[0, 1]`.
    pub field: NurbsCurve<4>,
    pub coarse: NurbsCurve<4>,
    /// Which ends of the across parameter carry a held curve of the field's own family.
    pub family: [bool; 2],
    /// Which ends of the field's own parameter carry a held crossing curve.
    pub crossing: [bool; 2],
}

/// A corner where held curves of both families meet: the two curves (ids as the refusals
/// count them), where it is (`[u, v]`, each 0 or 1), and the width its smallest cell needs.
pub(super) struct Corner {
    pub u: usize,
    pub v: usize,
    pub at: [f64; 2],
    pub cell: f64,
}

/// A term at one parameter along its field: `rho` and `rho'`, `a^2` and `(a^2)'`.
#[derive(Clone, Copy)]
struct AlongField {
    rho: [H; 2],
    a: [f64; 2],
}

/// A term at one parameter across its field: `beta` and `beta'`, `b^2` and `(b^2)'`.
#[derive(Clone, Copy)]
struct AcrossField {
    beta: [f64; 2],
    b: [f64; 2],
}

/// The side a parameter on `[0, 1]` is read from: below at the far end.
fn side(x: f64) -> Approach {
    if x >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The product of the distances from `x` to the ends of `[0, 1]` flagged in `ends`, and its
/// derivative. An empty product is 1.
fn distance_product(ends: [bool; 2], x: f64) -> [f64; 2] {
    match ends {
        [true, true] => [x * (1.0 - x), 1.0 - 2.0 * x],
        [true, false] => [x, 1.0],
        [false, true] => [1.0 - x, -1.0],
        [false, false] => [1.0, 0.0],
    }
}

/// A squared distance product `d^2` and its derivative `2 d d'`.
fn squared([d, dd]: [f64; 2]) -> [f64; 2] {
    [d * d, 2.0 * d * dd]
}

fn add(a: H, b: H) -> H {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}

fn scale(a: H, f: f64) -> H {
    a.map(|x| x * f)
}

fn gap(a: H, b: H) -> f64 {
    a.iter()
        .zip(&b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

impl Weighted {
    fn along(&self, s: f64) -> Result<AlongField, PatchError> {
        let [f, df] = self
            .field
            .derivs::<2>(s, side(s))
            .map_err(PatchError::Compatible)?;
        let [c, dc] = self
            .coarse
            .derivs::<2>(s, side(s))
            .map_err(PatchError::Compatible)?;
        let rho = [add(f, scale(c, -1.0)), add(df, scale(dc, -1.0))];
        Ok(AlongField {
            rho,
            a: squared(distance_product(self.crossing, s)),
        })
    }

    fn across(&self, t: f64) -> Result<AcrossField, PatchError> {
        let [[b], [db]] = self
            .beta
            .derivs::<2>(t, side(t))
            .map_err(PatchError::Compatible)?;
        Ok(AcrossField {
            beta: [b, db],
            b: squared(distance_product(self.family, t)),
        })
    }

    /// The `(ds, dt)`-th partial derivative of `W` (each order 0 or 1), the weight `P / (P + Q)`
    /// with `P = a^2`, `Q = b^2`; where `P + Q = 0` (a corner) the weight is taken as on the
    /// field's own curve, 1 with no slope (the pin's `Weighted::partial`).
    fn partial(&self, p: &AlongField, q: &AcrossField, ds: usize, dt: usize) -> H {
        let ([a, da], [b, db]) = (p.a, q.b);
        let sum = a + b;
        let (w, ws, wt, wst) = if self.crossing == [false, false] || sum <= 0.0 {
            (1.0, 0.0, 0.0, 0.0)
        } else {
            let sum2 = sum * sum;
            (
                a / sum,
                da * b / sum2,
                -a * db / sum2,
                da * db * (a - b) / (sum2 * sum),
            )
        };
        let ([r, dr], [be, dbe]) = (p.rho, q.beta);
        match (ds, dt) {
            (0, 0) => scale(r, be * w),
            (_, 0) => scale(add(scale(dr, w), scale(r, ws)), be),
            (0, _) => scale(r, dbe * w + be * wt),
            _ => add(
                scale(add(scale(dr, w), scale(r, ws)), dbe),
                scale(add(scale(dr, wt), scale(r, wst)), be),
            ),
        }
    }
}

/// The terms at a grid of parameters: each term's values along its field and across it, at
/// the u-parameters `us` and the v-parameters `vs` (the pin's `TermGrid`).
struct TermGrid {
    along: Vec<Vec<AlongField>>,
    across: Vec<Vec<AcrossField>>,
}

impl TermGrid {
    fn new(terms: &[Weighted], us: &[f64], vs: &[f64]) -> Result<Self, PatchError> {
        let mut along = Vec::with_capacity(terms.len());
        let mut across = Vec::with_capacity(terms.len());
        for term in terms {
            let (s, t) = if term.along_u { (us, vs) } else { (vs, us) };
            along.push(s.iter().map(|&x| term.along(x)).collect::<Result<_, _>>()?);
            across.push(
                t.iter()
                    .map(|&x| term.across(x))
                    .collect::<Result<_, _>>()?,
            );
        }
        Ok(Self { along, across })
    }

    /// The sum of the terms' `(du, dv)`-th partial derivatives at grid point `(i, j)`.
    fn sum(&self, terms: &[Weighted], i: usize, j: usize, du: usize, dv: usize) -> H {
        let mut sum = [0.0; 4];
        for ((term, along), across) in terms.iter().zip(&self.along).zip(&self.across) {
            let (s, t, ds, dt) = if term.along_u {
                (i, j, du, dv)
            } else {
                (j, i, dv, du)
            };
            if let (Some(p), Some(q)) = (along.get(s), across.get(t)) {
                sum = add(sum, term.partial(p, q, ds, dt));
            }
        }
        sum
    }
}

/// Adds the breaks `new` inside `(0, 1)` that are not within [`BREAK_GAP`] of one already
/// there, keeping them sorted; how many were added.
pub(super) fn add_breaks(breaks: &mut Vec<f64>, new: impl IntoIterator<Item = f64>) -> usize {
    let mut added = 0;
    for x in new {
        let fresh = x.is_finite()
            && x > 0.0
            && x < 1.0
            && !breaks.iter().any(|b| (b - x).abs() < BREAK_GAP);
        if fresh {
            breaks.push(x);
            added += 1;
        }
    }
    breaks.sort_by(f64::total_cmp);
    added
}

/// Breaks graded geometrically toward the end `at` (0 or 1) of sorted `breaks`: at `w/2`,
/// `w/4`, ... from it, `w` the end span's width, until the smallest cell is at most `cell` wide
/// (and no narrower than twice [`BREAK_GAP`]).
fn graded(breaks: &mut Vec<f64>, at: f64, cell: f64) {
    let n = breaks.len();
    let end = if at <= 0.0 {
        breaks.first().zip(breaks.get(1)).map(|(a, b)| b - a)
    } else {
        breaks
            .get(n.saturating_sub(1))
            .zip(breaks.get(n.saturating_sub(2)))
            .map(|(z, y)| z - y)
    };
    let mut width = end.unwrap_or(0.0);
    let mut new = Vec::new();
    while width > cell && width >= 4.0 * BREAK_GAP {
        width /= 2.0;
        new.push(if at <= 0.0 { width } else { 1.0 - width });
    }
    add_breaks(breaks, new);
}

/// The points [`SAMPLES`] of every span between `breaks`: (span, parameter).
fn samples(breaks: &[f64]) -> Vec<(usize, f64)> {
    let mut out = Vec::with_capacity(breaks.len().saturating_sub(1) * SAMPLES.len());
    for (span, w) in breaks.windows(2).enumerate() {
        if let [a, b] = w {
            for q in SAMPLES {
                out.push((span, a + (b - a) * q));
            }
        }
    }
    out
}

/// The cubic knot vector with simple knots at `breaks` (clamped on the first and last).
fn cubic_on(breaks: &[f64]) -> Result<KnotVector, PatchError> {
    let (Some(&a), Some(&b)) = (breaks.first(), breaks.last()) else {
        return Err(defect("the breaks of a weighted fit"));
    };
    let inner = breaks.get(1..breaks.len() - 1).unwrap_or_default();
    let knots = core::iter::repeat_n(a, 4)
        .chain(inner.iter().copied())
        .chain(core::iter::repeat_n(b, 4))
        .collect();
    KnotVector::new(3, knots).map_err(PatchError::Compatible)
}

/// The complete cubic interpolant on `kv` (simple knots at `breaks`) of the values at the
/// breaks and the first derivatives `d` at the two ends (the pin's `Interpolant::complete`):
/// its control points.
fn complete(
    kv: &KnotVector,
    breaks: &[f64],
    values: &[H],
    d: [H; 2],
) -> Result<Vec<H>, PatchError> {
    let [d0, d1] = d;
    interpolate_on(
        kv,
        values,
        breaks,
        &End::Tangent { d1: d0 },
        &End::Tangent { d1 },
    )
    .map(|s| s.points().to_vec())
    .map_err(|_| defect("a complete interpolant"))
}

/// A curve's value and first derivative at `x`.
fn jet(kv: &KnotVector, ctrl: &[H], x: f64) -> Result<[H; 2], PatchError> {
    NurbsCurve::<4>::new(kv.clone(), ctrl.to_vec(), None)
        .and_then(|c| c.derivs::<2>(x, side(x)))
        .map_err(PatchError::Compatible)
}

/// The fit's tensor net `net[a][b]` (a along u): the complete interpolant of the sum on the
/// breaks `ub` x `vb` (the pin's `tensor_fit` with two complete interpolants), from the sum at
/// the breaks `grid` (u-break `i`, v-break `j`).
fn tensor_complete(
    terms: &[Weighted],
    grid: &TermGrid,
    (ku, ub): (&KnotVector, &[f64]),
    (kv, vb): (&KnotVector, &[f64]),
) -> Result<Vec<Vec<H>>, PatchError> {
    let (nu, nv) = (ub.len(), vb.len());
    let row = |j: usize, dv: usize| {
        let values: Vec<H> = (0..nu).map(|i| grid.sum(terms, i, j, 0, dv)).collect();
        let ends = [
            grid.sum(terms, 0, j, 1, dv),
            grid.sum(terms, nu - 1, j, 1, dv),
        ];
        complete(ku, ub, &values, ends)
    };
    let rows: Vec<Vec<H>> = (0..nv).map(|j| row(j, 0)).collect::<Result<_, _>>()?;
    let (d0, d1) = (row(0, 1)?, row(nv - 1, 1)?);
    let mut net = Vec::with_capacity(nu + 2);
    for a in 0..nu + 2 {
        let at = |r: &[H]| r.get(a).copied().ok_or(defect("a weighted row"));
        let col: Vec<H> = rows.iter().map(|r| at(r)).collect::<Result<_, _>>()?;
        net.push(complete(kv, vb, &col, [at(&d0)?, at(&d1)?])?);
    }
    Ok(net)
}

/// The weighted terms summed and fitted as one cubic tensor spline (module docs; the pin's
/// `fit_weighted`), starting from the breaks `ub` and `vb` (sorted, from 0 to 1): the surface,
/// polynomial in homogeneous coordinates, to be added to the coarse sum.
///
/// # Errors
///
/// [`PatchUnsupported::CornerFit`] where splitting reaches [`MAX_SPANS`] more breaks in a
/// direction or adds none; [`PatchError::Stopped`].
pub(super) fn fit_weighted(
    terms: &[Weighted],
    corners: &[Corner],
    mut ub: Vec<f64>,
    mut vb: Vec<f64>,
    tol: [f64; 2],
    stop: &Stop,
) -> Result<NurbsSurface<4>, PatchError> {
    let [tol_pos, tol_der] = tol;
    let cap = [ub.len() + MAX_SPANS, vb.len() + MAX_SPANS];
    for c in corners {
        graded(&mut ub, c.at[0], c.cell);
        graded(&mut vb, c.at[1], c.cell);
    }
    loop {
        stop.check().map_err(|_| PatchError::Stopped)?;
        let (ku, kv) = (cubic_on(&ub)?, cubic_on(&vb)?);
        let grid = TermGrid::new(terms, &ub, &vb)?;
        let net = tensor_complete(terms, &grid, (&ku, &ub), (&kv, &vb))?;
        let (gu, gv) = (samples(&ub), samples(&vb));
        let at = |g: &[(usize, f64)]| g.iter().map(|s| s.1).collect::<Vec<_>>();
        let (gu_at, gv_at) = (at(&gu), at(&gv));
        let sgrid = TermGrid::new(terms, &gu_at, &gv_at)?;
        let mut failing: Vec<(usize, usize)> = Vec::new();
        // the worst misfit: its ratio and where (u, v)
        let mut worst: Option<(f64, [f64; 2])> = None;
        for (j, &(_, v)) in gv.iter().enumerate() {
            // the fit along u at v: each control column's value and v-derivative there
            let mut r0 = Vec::with_capacity(net.len());
            let mut r1 = Vec::with_capacity(net.len());
            for col in &net {
                let [p, dp] = jet(&kv, col, v)?;
                r0.push(p);
                r1.push(dp);
            }
            for (i, &(_, u)) in gu.iter().enumerate() {
                let [p, pu] = jet(&ku, &r0, u)?;
                let [pv, _] = jet(&ku, &r1, u)?;
                let off = [
                    gap(p, sgrid.sum(terms, i, j, 0, 0)) / tol_pos,
                    gap(pu, sgrid.sum(terms, i, j, 1, 0)) / tol_der,
                    gap(pv, sgrid.sum(terms, i, j, 0, 1)) / tol_der,
                ];
                let ratio = off.iter().copied().fold(0.0_f64, f64::max);
                if ratio > 1.0 || off.iter().any(|x| x.is_nan()) {
                    failing.push((i, j));
                    if worst.is_none_or(|w| ratio > w.0) {
                        worst = Some((ratio, [u, v]));
                    }
                }
            }
        }
        let Some((_, where_)) = worst else {
            let (cu, cv) = (net.len(), net.first().map_or(0, Vec::len));
            let points = Net::new(cu, cv, net.into_iter().flatten().collect())
                .map_err(PatchError::Surface)?;
            return NurbsSurface::new(ku, kv, points, None).map_err(PatchError::Surface);
        };
        // Which direction each failing sample's misfit comes from (the pin's reading of
        // `1 - I_u I_v = (1 - I_u) + I_u (1 - I_v)`): the misfit of interpolating along u alone
        // at the sample's v, and along v alone at its u. A cell is split in each direction
        // whose own misfit is past half the tolerance, in both where neither is.
        let rows = TermGrid::new(terms, &ub, &gv_at)?;
        let cols = TermGrid::new(terms, &gu_at, &vb)?;
        let (nu, nv) = (ub.len(), vb.len());
        let mut split_u = vec![false; nu.saturating_sub(1)];
        let mut split_v = vec![false; nv.saturating_sub(1)];
        let mut along_v: Vec<Option<[Vec<H>; 2]>> = vec![None; gv.len()];
        let mut along_u: Vec<Option<[Vec<H>; 2]>> = vec![None; gu.len()];
        for &(i, j) in &failing {
            let (Some(&(span_u, u)), Some(&(span_v, v))) = (gu.get(i), gv.get(j)) else {
                continue;
            };
            let exact = |du: usize, dv: usize| sgrid.sum(terms, i, j, du, dv);
            if along_v.get(j).is_some_and(Option::is_none) {
                let line = |dv: usize| {
                    let values: Vec<H> = (0..nu).map(|k| rows.sum(terms, k, j, 0, dv)).collect();
                    let ends = [
                        rows.sum(terms, 0, j, 1, dv),
                        rows.sum(terms, nu - 1, j, 1, dv),
                    ];
                    complete(&ku, &ub, &values, ends)
                };
                let fits = [line(0)?, line(1)?];
                if let Some(slot) = along_v.get_mut(j) {
                    *slot = Some(fits);
                }
            }
            if along_u.get(i).is_some_and(Option::is_none) {
                let line = |du: usize| {
                    let values: Vec<H> = (0..nv).map(|l| cols.sum(terms, i, l, du, 0)).collect();
                    let ends = [
                        cols.sum(terms, i, 0, du, 1),
                        cols.sum(terms, i, nv - 1, du, 1),
                    ];
                    complete(&kv, &vb, &values, ends)
                };
                let fits = [line(0)?, line(1)?];
                if let Some(slot) = along_u.get_mut(i) {
                    *slot = Some(fits);
                }
            }
            let misfit = |fits: Option<&[Vec<H>; 2]>,
                          k: &KnotVector,
                          x: f64,
                          along: [usize; 2],
                          cross: [usize; 2]|
             -> Result<f64, PatchError> {
                let Some([f0, f1]) = fits else {
                    return Ok(f64::INFINITY);
                };
                let [p, dp] = jet(k, f0, x)?;
                let [q, _] = jet(k, f1, x)?;
                Ok((gap(p, exact(0, 0)) / tol_pos)
                    .max(gap(dp, exact(along[0], along[1])) / tol_der)
                    .max(gap(q, exact(cross[0], cross[1])) / tol_der))
            };
            let ru = misfit(
                along_v.get(j).and_then(Option::as_ref),
                &ku,
                u,
                [1, 0],
                [0, 1],
            )?;
            let rv = misfit(
                along_u.get(i).and_then(Option::as_ref),
                &kv,
                v,
                [0, 1],
                [1, 0],
            )?;
            let (cut_u, cut_v) = match (ru > 0.5, rv > 0.5) {
                (false, false) => (true, true),
                both => both,
            };
            if cut_u && let Some(x) = split_u.get_mut(span_u) {
                *x = true;
            }
            if cut_v && let Some(x) = split_v.get_mut(span_v) {
                *x = true;
            }
        }
        let mids = |b: &[f64], split: &[bool]| -> Vec<f64> {
            b.windows(2)
                .zip(split)
                .filter_map(|(w, s)| match w {
                    [x, y] if *s => Some(f64::midpoint(*x, *y)),
                    _ => None,
                })
                .collect()
        };
        let (mu, mv) = (mids(&ub, &split_u), mids(&vb, &split_v));
        let added = add_breaks(&mut ub, mu) + add_breaks(&mut vb, mv);
        if added == 0 || ub.len() > cap[0] || vb.len() > cap[1] {
            let near = corners.iter().min_by(|a, b| {
                let d = |c: &Corner| (c.at[0] - where_[0]).abs().max((c.at[1] - where_[1]).abs());
                d(a).total_cmp(&d(b))
            });
            let Some(c) = near else {
                return Err(defect("a weighted term without a corner"));
            };
            return Err(PatchError::Unsupported(PatchUnsupported::CornerFit {
                u: c.u,
                v: c.v,
            }));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The weights of the two families add to 1 away from the corners, each is 1 along its own
    /// curve and 0 along a held curve crossing it.
    #[test]
    fn the_two_weights_add_to_one() {
        let w = |own: [bool; 2], other: [bool; 2], s: f64, t: f64| {
            let a = squared(distance_product(other, s))[0];
            let b = squared(distance_product(own, t))[0];
            a / (a + b)
        };
        for (u, v) in [(0.3, 0.6), (0.1, 0.9), (0.5, 0.5)] {
            let wu = w([true, false], [true, true], u, v);
            let wv = w([true, true], [true, false], v, u);
            assert!((wu + wv - 1.0).abs() < 1e-15, "{u} {v}");
        }
        assert_eq!(w([true, false], [true, true], 0.4, 0.0), 1.0);
        assert_eq!(w([true, false], [true, true], 0.0, 0.4), 0.0);
    }

    /// Grading toward an end halves the end cell until it is within the width asked; breaks
    /// already there are kept.
    #[test]
    fn grading_halves_the_end_cell_down_to_the_width() {
        let mut b = vec![0.0, 0.5, 1.0];
        graded(&mut b, 0.0, 0.1);
        assert_eq!(b, vec![0.0, 0.0625, 0.125, 0.25, 0.5, 1.0]);
        graded(&mut b, 1.0, 0.3);
        assert_eq!(b, vec![0.0, 0.0625, 0.125, 0.25, 0.5, 0.75, 1.0]);
        assert_eq!(add_breaks(&mut b, [0.5 + 1e-13, 2.0, 0.6]), 1);
    }
}
