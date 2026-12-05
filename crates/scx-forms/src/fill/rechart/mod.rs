// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/form_fill/rechart.rs` (pin
// 08ddd4cd09), which has no upstream.
// Changes: the pin's `Tensor` (degrees, knots, homogeneous controls v outer) is a
// `NurbsSurface<3>`; the source patch's homogeneous controls are read in the net order
// (u index outer); the binomials are `scx_nurbs::bezier::binomial`; the result is built by
// `scx_nurbs_surface::coons::surface_of_net` (polynomial where every weight is 1).
//! Exact Bernstein composition of a rational tensor with an oriented Duffy triangle. The
//! collapsed side keeps a bit-identical homogeneous pole column.
//!
//! | pin | here |
//! |---|---|
//! | `Tensor` | `NurbsSurface<3>` |
//! | `triangle_parameters` | [`triangle_parameters`] |
//! | `triangle` | [`triangle`] (ops' `duffy_triangle` folds in) |
//! | `filled`, `multiply`, `binomial` | private `filled`, `multiply`; `scx_nurbs::bezier::binomial` |
//! | `chart` | [`chart`] |

pub mod chart;

use scx_nurbs::KnotVector;
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::coons::surface_of_net;
use scx_nurbs_surface::parameter_line::homogeneous_net;

use crate::error::{Result, invalid};

const OP: &str = "fill::rechart";
/// The most Bernstein coefficients a Duffy composition holds (the pin's 289, `17 * 17`).
const MAX_COEFFICIENTS: usize = 289;
/// The highest degree sum of a composed patch (the pin's 16).
const MAX_DEGREE_SUM: usize = 16;

fn filled<T: Clone>(count: usize, value: T) -> Result<Vec<T>> {
    if count > MAX_COEFFICIENTS {
        return Err(invalid(OP, "Duffy coefficient budget"));
    }
    let mut output = Vec::new();
    output
        .try_reserve_exact(count)
        .map_err(|_| invalid(OP, "Duffy coefficient allocation"))?;
    output.resize(count, value);
    Ok(output)
}

/// The Bernstein grid of degree `degree + 1` of `input` (degree `degree`, r fastest) times
/// the bilinear factor with corner values `factor` (`[00, 10, 01, 11]`).
fn multiply(input: &[f64], degree: usize, factor: [f64; 4]) -> Result<Vec<f64>> {
    let width = degree + 1;
    let next = width + 1;
    let mut output = filled(next * next, 0.)?;
    for j in 0..width {
        for i in 0..width {
            let value = *input
                .get(i + width * j)
                .ok_or_else(|| invalid(OP, "incomplete Bernstein grid"))?;
            for b in 0..2 {
                for a in 0..2 {
                    let along_r = if a == 0 { width - i } else { i + 1 } as f64 / width as f64;
                    let along_t = if b == 0 { width - j } else { j + 1 } as f64 / width as f64;
                    let factor = *factor
                        .get(a + 2 * b)
                        .ok_or_else(|| invalid(OP, "bilinear factor"))?;
                    *output
                        .get_mut(i + a + next * (j + b))
                        .ok_or_else(|| invalid(OP, "Bernstein index"))? +=
                        value * factor * along_r * along_t;
                }
            }
        }
    }
    Ok(output)
}

/// The parameters in `domain` (`[[u0, u1], [v0, v1]]`) of three corners numbered around
/// `[00, 10, 11, 01]`.
///
/// # Errors
///
/// [`crate::FormsError::Invalid`] for a domain not finite and increasing, a corner past 3, a
/// parameter that overflows.
pub fn triangle_parameters(domain: [[f64; 2]; 2], corners: [usize; 3]) -> Result<[[f64; 2]; 3]> {
    if domain
        .iter()
        .any(|&[a, b]| !a.is_finite() || !b.is_finite() || a >= b)
    {
        return Err(invalid(OP, "triangle domain"));
    }
    let [[u0, u1], [v0, v1]] = domain;
    let positions = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    let mut output = [[0.; 2]; 3];
    for (out, corner) in output.iter_mut().zip(corners) {
        let [u, v] = *positions
            .get(corner)
            .ok_or_else(|| invalid(OP, "triangle corner"))?;
        *out = [u0 + (u1 - u0) * u, v0 + (v1 - v0) * v];
        if !out.iter().all(|x| x.is_finite()) {
            return Err(invalid(OP, "triangle parameter overflow"));
        }
    }
    Ok(output)
}

/// A single clamped Bezier patch (one span each way, degrees at least 1 and summing to at
/// most 16) composed with the Duffy map of the triangle on corners `corners` of its unit
/// square (numbered as [`triangle_parameters`]), oriented as the source: a patch of degree
/// `p + q` both ways on `[0, 1]^2` whose `u = 0` column is the first corner's homogeneous
/// control exactly.
///
/// # Errors
///
/// [`crate::FormsError::Invalid`] for a patch that is not one clamped Bezier span, degrees
/// outside the bound, a triangle against the source orientation, a composed control that
/// overflows or loses its positive weight; [`crate::FormsError::Coons`] where the result
/// cannot be built.
pub fn triangle(source: &NurbsSurface<3>, corners: [usize; 3]) -> Result<NurbsSurface<3>> {
    use scx_nurbs_surface::ParamAxis::{U, V};
    let (ku, kv) = (source.knot_vector(U), source.knot_vector(V));
    let [p, q] = [ku.degree(), kv.degree()];
    let sum = p
        .checked_add(q)
        .filter(|&d| d <= MAX_DEGREE_SUM && p > 0 && q > 0)
        .ok_or_else(|| invalid(OP, "bounded Bezier tensor degree"))?;
    for axis in [ku, kv] {
        if axis.point_count() != axis.degree() + 1 || !axis.is_clamped() {
            return Err(invalid(OP, "one clamped Bezier knot span required"));
        }
    }
    // Net order: control (i, j) at i * (q + 1) + j.
    let controls = homogeneous_net(source);
    let control = |i: usize, j: usize| {
        controls
            .get(i * (q + 1) + j)
            .copied()
            .ok_or_else(|| invalid(OP, "source control index"))
    };
    let [a, b, c] = triangle_parameters([[0., 1.], [0., 1.]], corners)?;
    if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) <= 0. {
        return Err(invalid(OP, "triangle must follow the source orientation"));
    }
    let u = [a[0], b[0], a[0], c[0]];
    let v = [a[1], b[1], a[1], c[1]];
    let width = sum + 1;
    // The composed grid, r (the result's u) fastest.
    let mut output = filled(width * width, [0.; 4])?;
    for j in 0..=q {
        for i in 0..=p {
            let mut coefficient = vec![1.];
            let mut current = 0;
            for (power, count, factor) in [(i, p, u), (j, q, v)] {
                for k in 0..count {
                    coefficient = multiply(
                        &coefficient,
                        current,
                        if k < power {
                            factor
                        } else {
                            factor.map(|x| 1. - x)
                        },
                    )?;
                    current += 1;
                }
            }
            let point = control(i, j)?;
            let binomial = |n, k| {
                scx_nurbs::bezier::binomial(n, k).ok_or_else(|| invalid(OP, "Bezier binomial"))
            };
            let scale = binomial(p, i)? * binomial(q, j)?;
            for (out, weight) in output.iter_mut().zip(coefficient) {
                for (out, point) in out.iter_mut().zip(point) {
                    *out += point * scale * weight;
                }
            }
        }
    }
    let pole_i = if a[0] == 0. { 0 } else { p };
    let pole_j = if a[1] == 0. { 0 } else { q };
    let pole = control(pole_i, pole_j)?;
    for row in output.chunks_exact_mut(width) {
        if let Some(first) = row.first_mut() {
            *first = pole;
        }
    }
    if output
        .iter()
        .any(|&[x, y, z, w]| [x, y, z, w].iter().any(|x| !x.is_finite()) || w <= 0.)
    {
        return Err(invalid(OP, "Duffy homogeneous overflow"));
    }
    let knots = || {
        KnotVector::new(
            sum,
            core::iter::repeat_n(0., width)
                .chain(core::iter::repeat_n(1., width))
                .collect(),
        )
        .map_err(crate::FormsError::Nurbs)
    };
    // The grid runs r fastest (v outer); the net is u outer.
    let net = (0..width)
        .flat_map(|i| (0..width).map(move |j| (i, j)))
        .map(|(i, j)| {
            output
                .get(i + width * j)
                .copied()
                .ok_or_else(|| invalid(OP, "Duffy net index"))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(surface_of_net(knots()?, knots()?, width, width, &net)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::Approach;
    use scx_nurbs_surface::Net;

    fn bezier(degree: usize) -> KnotVector {
        KnotVector::new(
            degree,
            core::iter::repeat_n(0., degree + 1)
                .chain(core::iter::repeat_n(1., degree + 1))
                .collect(),
        )
        .unwrap()
    }

    fn rational(
        ku: KnotVector,
        kv: KnotVector,
        nu: usize,
        nv: usize,
        h: &[[f64; 4]],
    ) -> NurbsSurface<3> {
        let weighted = Net::new(nu, nv, h.iter().map(|&[x, y, z, _]| [x, y, z]).collect()).unwrap();
        let weights = Net::new(nu, nv, h.iter().map(|p| p[3]).collect()).unwrap();
        NurbsSurface::from_homogeneous(ku, kv, weighted, weights).unwrap()
    }

    const ABOVE: [Approach; 2] = [Approach::Above; 2];

    fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
        a.iter()
            .zip(b)
            .map(|(a, b)| (a - b) * (a - b))
            .sum::<f64>()
            .sqrt()
    }

    #[test]
    fn duffy_composition_preserves_rational_surface_and_explicit_pole() {
        // Net order, u index outer.
        let controls = (0..3)
            .flat_map(|i| {
                (0..3).map(move |j| {
                    let (u, v) = (f64::from(i) / 2., f64::from(j) / 2.);
                    let w = 1. + f64::from(i + j) / 8.;
                    [u * w, v * w, u * v * w, w]
                })
            })
            .collect::<Vec<_>>();
        let source = rational(bezier(2), bezier(2), 3, 3, &controls);
        let tensor = triangle(&source, [0, 1, 3]).unwrap();
        let net = homogeneous_net(&tensor);
        let count = tensor
            .knot_vector(scx_nurbs_surface::ParamAxis::U)
            .point_count();
        // The pole column `u = 0`: the first `count` controls of the net.
        for h in net.iter().take(count) {
            assert_eq!(*h, controls[0]);
        }
        for r in [0., 0.125, 0.5, 1.] {
            for t in [0., 0.2, 0.8, 1.] {
                let expected = source.point([r * (1. - t), r * t], ABOVE).unwrap();
                let actual = tensor.point([r, t], ABOVE).unwrap();
                assert!(distance(actual, expected) < 1e-12, "r={r},t={t}");
            }
        }
        assert!(triangle(&source, [0, 3, 1]).is_err());
        // The pin's `[usize::MAX, 2]` degree refusal: such a knot vector cannot be built.
        assert!(KnotVector::new(usize::MAX, vec![]).is_err());
    }
}
