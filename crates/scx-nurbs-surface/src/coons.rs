// Written for solidcorex. Apache-2.0.
//! The bilinearly blended Coons net of four compatible boundary rows (Coons 1967; Farin,
//! *Curves and Surfaces for CAGD*, §22.2), on the rows' Greville abscissae, in homogeneous
//! coordinates.
//!
//! With the bottom row `b` (`v = 0`) and the top row `t` (`v = 1`) on the `u` knots, the left
//! row `l` (`u = 0`) and the right row `r` (`u = 1`) on the `v` knots, and `e_i`, `x_j` the
//! Greville abscissae, the interior control `(i, j)` is
//!
//! `(1 - x_j) b_i + x_j t_i + (1 - e_i) (l_j - L(x_j)) + e_i (r_j - R(x_j))`,
//!
//! `L` and `R` the chords of the bottom and top rows' first and last points. The blend is
//! linear in its rows, so it reproduces a bilinear patch exactly and the patch's sides are the
//! rows themselves: the boundary rows and columns of the net are the given rows bit for bit.
//! Where the rows' corners differ in their last bits, the bottom and top rows own them.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `geom::form_fill::coons` (Forms) and the patch's private net, two copies | [`coons`], one blend for both |
//! | Cartesian points and weights returned separately, `rational` flag | a [`NurbsSurface`], polynomial where every weight is 1 |
//! | knot vectors as slices, checked for a clamped unit domain | [`KnotVector`]s, a domain other than `[0, 1]` refused |

use core::fmt;

use scx_num::error::ErrorKind;
use scx_nurbs::KnotVector;

use crate::{Net, NurbsSurface, NurbsSurfaceError};

/// A homogeneous point `(w x, w y, w z, w)`.
pub type Homogeneous = [f64; 4];

/// The four boundary rows of a Coons net, in homogeneous coordinates: `bottom` (`v = 0`) and
/// `top` (`v = 1`) run in `u`, `left` (`u = 0`) and `right` (`u = 1`) run in `v`.
#[derive(Clone, Copy, Debug)]
pub struct Rows<'a> {
    /// The `v = 0` row, one point per `u` control.
    pub bottom: &'a [Homogeneous],
    /// The `v = 1` row, one point per `u` control.
    pub top: &'a [Homogeneous],
    /// The `u = 0` row, one point per `v` control.
    pub left: &'a [Homogeneous],
    /// The `u = 1` row, one point per `v` control.
    pub right: &'a [Homogeneous],
}

/// Why a Coons net cannot be built.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum CoonsError {
    /// A knot vector is not clamped on `[0, 1]`.
    Domain,
    /// A row's length is not its knot vector's control count.
    RowLength {
        /// The points the knot vector needs.
        expected: usize,
        /// The points given.
        got: usize,
    },
    /// A control of the net has a weight that is not positive and finite.
    Weights,
    /// The surface of the net cannot be built.
    Surface(NurbsSurfaceError),
}

impl CoonsError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Domain | Self::RowLength { .. } => ErrorKind::Refused,
            Self::Weights => ErrorKind::Unsupported,
            Self::Surface(e) => e.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Domain => "coons_domain",
            Self::RowLength { .. } => "coons_row_length",
            Self::Weights => "coons_weights",
            Self::Surface(_) => "coons_surface",
        }
    }
}

impl fmt::Display for CoonsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Domain => f.write_str("a Coons knot vector is not clamped on [0, 1]"),
            Self::RowLength { expected, got } => {
                write!(f, "a Coons row has {got} points, its knots need {expected}")
            }
            Self::Weights => f.write_str("a Coons control's weight is not positive and finite"),
            Self::Surface(_) => f.write_str("the Coons net is not a surface"),
        }
    }
}

impl std::error::Error for CoonsError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            _ => None,
        }
    }
}

/// The Greville abscissae of a knot vector clamped on `[0, 1]`:
/// `(k_(i+1) + ... + k_(i+p)) / p`, the ends exactly 0 and 1.
///
/// # Errors
///
/// [`CoonsError::Domain`] where the knot vector is not clamped on `[0, 1]`.
pub fn greville(kv: &KnotVector) -> Result<Vec<f64>, CoonsError> {
    let k = kv.knots();
    if !kv.is_clamped() || k.first() != Some(&0.0) || k.last() != Some(&1.0) {
        return Err(CoonsError::Domain);
    }
    let p = kv.degree();
    let n = kv.point_count();
    let mut out: Vec<f64> = (0..n)
        .map(|i| {
            k.get(i + 1..=i + p)
                .map_or(0.0, |s| s.iter().sum::<f64>() / p as f64)
        })
        .collect();
    // The ends exactly, so the corner rows are the sides themselves.
    if let Some(f) = out.first_mut() {
        *f = 0.0;
    }
    if let Some(l) = out.last_mut() {
        *l = 1.0;
    }
    Ok(out)
}

/// `(1 - x) a + x b`, coordinate by coordinate.
pub fn lerp(a: Homogeneous, b: Homogeneous, x: f64) -> Homogeneous {
    let mut out = [0.0; 4];
    for ((o, p), q) in out.iter_mut().zip(a).zip(b) {
        *o = (1.0 - x) * p + x * q;
    }
    out
}

/// The Coons net of `rows` on `ku` (bottom and top) by `kv` (left and right), row-major with
/// row `i` the points of `u` index `i` (the module docs give the blend), in homogeneous
/// coordinates. The boundary rows and columns are the given rows; the bottom and top rows
/// own the corners.
///
/// # Errors
///
/// [`CoonsError::Domain`] or [`CoonsError::RowLength`] for rows that do not fit the knots.
pub fn coons_net(
    ku: &KnotVector,
    kv: &KnotVector,
    rows: Rows<'_>,
) -> Result<Vec<Homogeneous>, CoonsError> {
    let (eta, xi) = (greville(ku)?, greville(kv)?);
    let (nu, nv) = (eta.len(), xi.len());
    for (row, expected) in [
        (rows.bottom, nu),
        (rows.top, nu),
        (rows.left, nv),
        (rows.right, nv),
    ] {
        if row.len() != expected {
            return Err(CoonsError::RowLength {
                expected,
                got: row.len(),
            });
        }
    }
    let (bp, tp, lp, rp) = (rows.bottom, rows.top, rows.left, rows.right);
    let (Some(&b0), Some(&b1), Some(&t0), Some(&t1)) =
        (bp.first(), bp.last(), tp.first(), tp.last())
    else {
        return Err(CoonsError::RowLength {
            expected: nu,
            got: 0,
        });
    };
    let mut homogeneous = Vec::with_capacity(nu * nv);
    for (i, ((&bi, &ti), &e)) in bp.iter().zip(tp).zip(&eta).enumerate() {
        for (j, ((&lj, &rj), &x)) in lp.iter().zip(rp).zip(&xi).enumerate() {
            let h = if j == 0 {
                bi
            } else if j + 1 == nv {
                ti
            } else if i == 0 {
                lj
            } else if i + 1 == nu {
                rj
            } else {
                let mut h = lerp(bi, ti, x);
                let (lc, rc) = (lerp(b0, t0, x), lerp(b1, t1, x));
                for ((((o, l), l_ends), r), r_ends) in h.iter_mut().zip(lj).zip(lc).zip(rj).zip(rc)
                {
                    *o += (1.0 - e) * (l - l_ends) + e * (r - r_ends);
                }
                h
            };
            homogeneous.push(h);
        }
    }
    Ok(homogeneous)
}

/// The surface of a homogeneous net of `nu` by `nv` points on `ku` by `kv` (row-major, row
/// `i` the points of `u` index `i`): polynomial where every weight is 1.
///
/// # Errors
///
/// [`CoonsError::Weights`] where a weight is not positive and finite;
/// [`CoonsError::Surface`] where the net does not fit the knots.
pub fn surface_of_net(
    ku: KnotVector,
    kv: KnotVector,
    nu: usize,
    nv: usize,
    homogeneous: &[Homogeneous],
) -> Result<NurbsSurface<3>, CoonsError> {
    if homogeneous
        .iter()
        .any(|h| !(h[3] > 0.0 && h[3].is_finite()))
    {
        return Err(CoonsError::Weights);
    }
    let surface = if homogeneous.iter().all(|h| h[3] == 1.0) {
        let points = homogeneous.iter().map(|h| [h[0], h[1], h[2]]).collect();
        let net = Net::new(nu, nv, points).map_err(CoonsError::Surface)?;
        NurbsSurface::new(ku, kv, net, None)
    } else {
        let weighted = homogeneous.iter().map(|h| [h[0], h[1], h[2]]).collect();
        let weights = homogeneous.iter().map(|h| h[3]).collect();
        let weighted = Net::new(nu, nv, weighted).map_err(CoonsError::Surface)?;
        let weights = Net::new(nu, nv, weights).map_err(CoonsError::Surface)?;
        NurbsSurface::from_homogeneous(ku, kv, weighted, weights)
    };
    surface.map_err(CoonsError::Surface)
}

/// The Coons patch of `rows` on `ku` by `kv`: [`coons_net`] as a surface
/// ([`surface_of_net`]).
///
/// # Errors
///
/// As [`coons_net`] and [`surface_of_net`].
pub fn coons(
    ku: KnotVector,
    kv: KnotVector,
    rows: Rows<'_>,
) -> Result<NurbsSurface<3>, CoonsError> {
    let net = coons_net(&ku, &kv, rows)?;
    let (nu, nv) = (ku.point_count(), kv.point_count());
    surface_of_net(ku, kv, nu, nv, &net)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kv(p: usize, knots: &[f64]) -> KnotVector {
        KnotVector::new(p, knots.to_vec()).unwrap()
    }

    #[test]
    fn a_bilinear_patch_is_reproduced_and_its_sides_are_the_rows() {
        let k = kv(3, &[0., 0., 0., 0., 1., 1., 1., 1.]);
        let t = [0., 1. / 3., 2. / 3., 1.];
        let bottom = t.map(|x| [x, 0., 0., 1.]);
        let top = t.map(|x| [x, 1., x, 1.]);
        let left = t.map(|y| [0., y, 0., 1.]);
        let right = t.map(|y| [1., y, y, 1.]);
        let rows = Rows {
            bottom: &bottom,
            top: &top,
            left: &left,
            right: &right,
        };
        let net = coons_net(&k, &k, rows).unwrap();
        for (n, h) in net.iter().enumerate() {
            let (x, y) = (t[n / 4], t[n % 4]);
            assert!((h[0] - x).abs() < 1e-15 && (h[1] - y).abs() < 1e-15);
            assert!((h[2] - x * y).abs() < 1e-15 && h[3] == 1.0);
        }
        for j in 0..4 {
            assert_eq!(net[j], left[j]);
            assert_eq!(net[12 + j], right[j]);
            assert_eq!(net[4 * j], bottom[j]);
            assert_eq!(net[4 * j + 3], top[j]);
        }
        assert!(coons(k.clone(), k, rows).unwrap().weights().is_none());
    }

    #[test]
    fn a_row_off_its_knots_or_a_domain_off_the_unit_is_refused() {
        let k = kv(1, &[0., 0., 1., 1.]);
        let bottom = [[0., 0., 0., 1.], [1., 0., 0., 1.]];
        let top = [[0., 1., 0., 1.], [1., 1., 0., 1.]];
        let left = [bottom[0], top[0]];
        let right = [bottom[1], top[1]];
        let rows = Rows {
            bottom: &bottom[..1],
            top: &top,
            left: &left,
            right: &right,
        };
        assert_eq!(
            coons_net(&k, &k, rows),
            Err(CoonsError::RowLength {
                expected: 2,
                got: 1
            })
        );
        let rows = Rows {
            bottom: &bottom,
            ..rows
        };
        let off = kv(1, &[2., 2., 3., 3.]);
        assert_eq!(coons_net(&off, &k, rows), Err(CoonsError::Domain));
        let mut weightless = top;
        weightless[1][3] = 0.0;
        let rows = Rows {
            top: &weightless,
            ..rows
        };
        assert_eq!(coons(k.clone(), k, rows), Err(CoonsError::Weights));
    }
}
