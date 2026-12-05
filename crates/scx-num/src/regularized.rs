// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/regularized_fit.rs` (pin
// 08ddd4cd09, #8877), which has no upstream.
// Changes: refusals are [`RegularizedError`], where the pin returned its invalid-input error
// with a reason; the pin's guards against a missing factor row or entry cannot fail (every
// row is built before it is read) and are cell reads here. Same arithmetic, in the same
// order.
//! The damped least squares fit of the Forms edits: the `x` that minimises
//! `|A x - b|² + damping |x|²` for a small dense system, solved in the smaller of its row and
//! column spaces by one Cholesky factorisation of a positive definite Gram matrix.
//!
//! With more rows than columns the normal equations `(AᵀA + damping I) x = Aᵀ b` are solved;
//! otherwise `(A Aᵀ + damping I) y = b`, and `x = Aᵀ y`. Both are the same minimiser. A
//! positive damping makes either matrix positive definite, so constraints that overlap or
//! repeat still give the least change that meets them best.
//!
//! | Rust | solidcore (`geom::regularized_fit`) |
//! |---|---|
//! | [`damped_least_squares`] (`dot`) | `solve` (and `dot`) |
//! | [`RegularizedError`] | `invalid` |

use core::fmt;

use crate::error::ErrorKind;

/// The most columns (unknowns) a system may have (the pin's).
pub const MAX_COLUMNS: usize = 768;
/// The most rows (constraints) a system may have (the pin's).
pub const MAX_ROWS: usize = 2304;
/// A Cholesky pivot at most this is none: the system is too ill-conditioned (the pin's).
const PIVOT_FLOOR: f64 = 1e-18;

/// The `x` of `columns` unknowns minimising `|A x - b|² + damping |x|²`, `A` the rows
/// `coefficients` (each `columns` long) and `b` the `rhs` (module notes).
///
/// # Errors
///
/// [`RegularizedError::Shape`] for no or too many rows or columns, a row not `columns` long,
/// or a damping not finite and positive; [`RegularizedError::NotFinite`] for a number of the
/// system or of the solution that is not finite; [`RegularizedError::IllConditioned`] where a
/// pivot of the factorisation is at most `1e-18`.
pub fn damped_least_squares(
    coefficients: &[Vec<f64>],
    rhs: &[f64],
    columns: usize,
    damping: f64,
) -> Result<Vec<f64>, RegularizedError> {
    if !(1..=MAX_COLUMNS).contains(&columns)
        || !(1..=MAX_ROWS).contains(&rhs.len())
        || rhs.len() != coefficients.len()
        || !damping.is_finite()
        || damping <= 0.0
        || coefficients.iter().any(|row| row.len() != columns)
    {
        return Err(RegularizedError::Shape {
            rows: coefficients.len(),
            columns,
        });
    }
    if rhs
        .iter()
        .chain(coefficients.iter().flatten())
        .any(|v| !v.is_finite())
    {
        return Err(RegularizedError::NotFinite);
    }
    let column_space = columns < rhs.len();
    let transposed: Vec<Vec<f64>>;
    let gram: &[Vec<f64>] = if column_space {
        transposed = (0..columns)
            .map(|i| {
                coefficients
                    .iter()
                    .map(|row| row.get(i).copied().unwrap_or(0.0))
                    .collect()
            })
            .collect();
        &transposed
    } else {
        coefficients
    };
    // The lower Cholesky factor of `G Gᵀ + damping I`, row `i` holding its `i + 1` entries.
    let mut lower: Vec<Vec<f64>> = Vec::with_capacity(gram.len());
    for (i, row) in gram.iter().enumerate() {
        let mut entries = Vec::with_capacity(i + 1);
        for (j, other) in gram.iter().enumerate().take(i + 1) {
            let mut value = dot(row, other);
            if i == j {
                value += damping;
                value -= dot(&entries, &entries);
                if !value.is_finite() || value <= PIVOT_FLOOR {
                    return Err(RegularizedError::IllConditioned { row: i });
                }
                entries.push(value.sqrt());
            } else {
                let previous = lower.get(j).map_or(&[][..], Vec::as_slice);
                let (diagonal, prefix) = previous.split_last().unwrap_or((&f64::NAN, &[]));
                value -= dot(&entries, prefix);
                entries.push(value / diagonal);
            }
        }
        lower.push(entries);
    }
    let mut solution: Vec<f64> = if column_space {
        gram.iter().map(|column| dot(column, rhs)).collect()
    } else {
        rhs.to_vec()
    };
    for (i, row) in lower.iter().enumerate() {
        let (diagonal, prefix) = row.split_last().unwrap_or((&f64::NAN, &[]));
        let mut value = solution.get(i).copied().unwrap_or(0.0);
        for (&a, &b) in prefix.iter().zip(&solution) {
            value -= a * b;
        }
        if let Some(x) = solution.get_mut(i) {
            *x = value / diagonal;
        }
    }
    for (i, row) in lower.iter().enumerate().rev() {
        let diagonal = row.last().copied().unwrap_or(f64::NAN);
        let mut value = solution.get(i).copied().unwrap_or(0.0);
        for (other, &x) in lower.iter().zip(&solution).skip(i + 1) {
            value -= other.get(i).copied().unwrap_or(0.0) * x;
        }
        if let Some(x) = solution.get_mut(i) {
            *x = value / diagonal;
        }
    }
    let result = if column_space {
        solution
    } else {
        let mut result = vec![0.0; columns];
        for (row, value) in coefficients.iter().zip(solution) {
            for (out, a) in result.iter_mut().zip(row) {
                *out += a * value;
            }
        }
        result
    };
    if result.iter().any(|v| !v.is_finite()) {
        return Err(RegularizedError::NotFinite);
    }
    Ok(result)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// Why a damped least squares fit is not solved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RegularizedError {
    /// No rows or columns, more than [`MAX_ROWS`] or [`MAX_COLUMNS`], a row not `columns`
    /// long, or a damping not finite and positive.
    Shape {
        /// The rows given.
        rows: usize,
        /// The columns asked.
        columns: usize,
    },
    /// A number of the system, or of its solution, is not finite.
    NotFinite,
    /// A pivot of the factorisation is too small: the damped system is ill-conditioned.
    IllConditioned {
        /// The row whose pivot failed.
        row: usize,
    },
}

impl RegularizedError {
    /// The cause's kind (research 62 §10): a refused request.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Shape { .. } => "regularized_shape",
            Self::NotFinite => "regularized_not_finite",
            Self::IllConditioned { .. } => "regularized_ill_conditioned",
        }
    }
}

impl fmt::Display for RegularizedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape { rows, columns } => write!(
                f,
                "a damped fit of {rows} rows and {columns} columns is not a bounded system"
            ),
            Self::NotFinite => f.write_str("the damped fit holds a number that is not finite"),
            Self::IllConditioned { row } => {
                write!(f, "the damped fit is ill-conditioned at row {row}")
            }
        }
    }
}

impl std::error::Error for RegularizedError {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coupled_column_and_row_space_factors_solve_multiple_components() {
        let column = damped_least_squares(
            &[vec![1.0, 1.0], vec![1.0, 0.0], vec![0.0, 1.0]],
            &[2.0, 1.0, 1.0],
            2,
            1.0,
        )
        .expect("a fit");
        let row = damped_least_squares(
            &[vec![1.0, 1.0, 0.0], vec![1.0, 0.0, 1.0]],
            &[3.0, 3.0],
            3,
            1.0,
        )
        .expect("a fit");
        for (actual, expected) in column
            .into_iter()
            .zip([0.75, 0.75])
            .chain(row.into_iter().zip([1.5, 0.75, 0.75]))
        {
            assert!((actual - expected).abs() < 1e-12, "{actual} != {expected}");
        }
    }

    #[test]
    fn underdetermined_fit_shares_change_between_identical_controls() {
        let solution = damped_least_squares(&[vec![1.0, 1.0]], &[6.0], 2, 1.0).expect("a fit");
        assert!((solution[0] - 2.0).abs() < 1e-14 && solution[0] == solution[1]);
    }

    #[test]
    fn overdetermined_fit_minimizes_the_regularized_error() {
        let solution =
            damped_least_squares(&[vec![1.0], vec![1.0]], &[2.0, 4.0], 1, 1.0).expect("a fit");
        assert!((solution[0] - 2.0).abs() < 1e-14);
        assert_eq!(
            damped_least_squares(&[vec![1.0]], &[f64::NAN], 1, 1.0),
            Err(RegularizedError::NotFinite)
        );
        assert!(matches!(
            damped_least_squares(&[vec![1.0]], &[1.0], 2, 1.0),
            Err(RegularizedError::Shape { .. })
        ));
    }
}
