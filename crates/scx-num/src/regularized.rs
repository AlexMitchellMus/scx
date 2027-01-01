// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/regularized_fit.rs` (pin
// 08ddd4cd09, #8877), which has no upstream.
// Changes: refusals are [`RegularizedError`], where the pin returned its invalid-input error
// with a reason; the pin's guards against a missing factor row or entry cannot fail (every
// row is built before it is read) and are cell reads here. The pin factors the Gram matrix by
// Cholesky, and its rounding can be larger than the damping: here the triangle comes from the
// orthogonal factors of `A` or `Aᵀ` with `sqrt(damping) I` below it (issue #4259).
//! The damped least squares fit of the Forms edits: the `x` that minimises
//! `|A x - b|² + damping |x|²` for a small dense system, solved in the smaller of its row and
//! column spaces by one triangular factor of `A` or `Aᵀ` with the root of the damping below it.
//!
//! With more rows than columns, `R` is the triangle of `[A; sqrt(damping) I]`, and `R x = z`
//! with `z` the part of `b` that the same reflections leave above; otherwise `R` is the triangle
//! of `[Aᵀ; sqrt(damping) I]`, and the reflections take the `z` of `Rᵀ z = b` to `x` and what
//! the constraints leave unmet over `sqrt(damping)` ([`shortest_solution`]). Both are the same
//! minimiser. No Gram matrix is formed: its rounding, some `2^-53` of the squares of `A`, can be
//! larger than the damping. A positive damping leaves no column of either matrix dependent, so
//! constraints that overlap or repeat still give the least change that meets them best. Where
//! repeated constraints ask for different values the answer has fewer right digits: a last bit in
//! one of them moves it along what they hardly feel. What they predict keeps its digits.
//!
//! | Rust | solidcore (`geom::regularized_fit`) |
//! |---|---|
//! | [`damped_least_squares`] | `solve` (and `dot`) |
//! | [`RegularizedError`] | `invalid` |

use core::fmt;

use crate::dense::{Shortest, shortest_solution, triangular_factor};
use crate::error::ErrorKind;
use crate::matrix::Matrix;

/// The most columns (unknowns) a system may have (the pin's).
pub const MAX_COLUMNS: usize = 768;
/// The most rows (constraints) a system may have (the pin's).
pub const MAX_ROWS: usize = 2304;
/// A diagonal entry of the triangle whose square is at most this counts as zero: the system is too
/// ill-conditioned (the pin's).
const PIVOT_FLOOR: f64 = 1e-18;

/// The `x` of `columns` unknowns minimising `|A x - b|² + damping |x|²`, `A` the rows
/// `coefficients` (each `columns` long) and `b` the `rhs` (module notes).
///
/// # Errors
///
/// [`RegularizedError::Shape`] for no or too many rows or columns, a row not `columns` long,
/// or a damping not finite and positive; [`RegularizedError::NotFinite`] for a number of the
/// system, of its triangle or of the solution that is not finite;
/// [`RegularizedError::IllConditioned`] where the square of a diagonal entry of the triangle is
/// at most `1e-18`, or the entry is within the rounding of its column;
/// [`RegularizedError::Worse`] where the answer is so far rounded that no change is better.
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
    // The smaller side of `A`: its columns and then `b`, or its rows. `sqrt(damping) I` is below, or
    // above where no coefficient is as large: under larger rows, small ones lose their last digits.
    let column_space = columns < rhs.len();
    let (count, width, long) = if column_space {
        (columns, columns + 1, rhs.len())
    } else {
        (rhs.len(), rhs.len(), columns)
    };
    let mut stacked = Vec::with_capacity((long + count) * width);
    let root = damping.sqrt();
    let below = coefficients.iter().flatten().any(|a| a.abs() >= root);
    let damped = |i: usize| (0..width).map(move |j| if i == j { root } else { 0.0 });
    if !below {
        stacked.extend((0..count).flat_map(damped));
    }
    if column_space {
        for (row, &b) in coefficients.iter().zip(rhs) {
            stacked.extend_from_slice(row);
            stacked.push(b);
        }
    } else {
        for i in 0..columns {
            stacked.extend(coefficients.iter().filter_map(|row| row.get(i)));
        }
    }
    if below {
        stacked.extend((0..count).flat_map(damped));
    }
    let stacked = Matrix::from_row_major(long + count, width, stacked).ok();
    let (triangle, shortest) = if column_space {
        (stacked.and_then(|a| triangular_factor(&a)), None)
    } else {
        stacked
            .and_then(|a| shortest_solution(&a, rhs))
            .map_or((None, None), |s: Shortest| (Some(s.triangle), s.solution))
    };
    let triangle = triangle.ok_or(RegularizedError::NotFinite)?;
    let rounding = (long + count) as f64 * f64::EPSILON;
    // Row `i` of the triangle from its diagonal on, with the part of `b` last in the column space.
    let mut upper: Vec<&[f64]> = Vec::with_capacity(count);
    for (i, row) in triangle
        .as_slice()
        .chunks_exact(width)
        .take(count)
        .enumerate()
    {
        let row = row.get(i..).unwrap_or_default();
        let diagonal = row.first().copied().unwrap_or(0.0);
        let above = triangle.as_slice().iter().skip(i).step_by(width).take(i);
        let most = above.fold(0.0, |most: f64, r| most.max(r.abs()));
        if diagonal * diagonal <= PIVOT_FLOOR || diagonal.abs() <= rounding * most {
            return Err(RegularizedError::IllConditioned { row: i });
        }
        upper.push(row);
    }
    let mut result: Vec<f64> = if column_space {
        // `R x = z`, from the last row.
        let mut solution: Vec<f64> = upper.iter().filter_map(|row| row.last().copied()).collect();
        for (i, row) in upper.iter().enumerate().rev() {
            if let Some((first, rest)) = solution.get_mut(i..).and_then(<[f64]>::split_first_mut)
                && let Some((diagonal, after)) = row.split_first()
            {
                for (&r, &x) in after.iter().zip(&*rest) {
                    *first -= r * x;
                }
                *first /= diagonal;
            }
        }
        solution
    } else {
        // (beside them, what is unmet over `sqrt(damping)`)
        let found = shortest.ok_or(RegularizedError::NotFinite)?;
        let from = if below { 0 } else { count };
        found.into_iter().skip(from).take(columns).collect()
    };
    // An unknown that no constraint uses stays where it is: its damping alone counts.
    let mut used = vec![false; columns];
    for row in coefficients {
        for (used, a) in used.iter_mut().zip(row) {
            *used |= *a != 0.0;
        }
    }
    for (x, used) in result.iter_mut().zip(used) {
        if !used {
            *x = 0.0;
        }
    }
    if result.iter().any(|v| !v.is_finite()) {
        return Err(RegularizedError::NotFinite);
    }
    // perf: one more product of `A` and `x`, little beside the factors
    if worse_than_no_change(coefficients, rhs, damping, &result) {
        return Err(RegularizedError::Worse);
    }
    Ok(result)
}

/// Whether `|A x - b|² + damping |x|²` is larger at `x` than at 0, by more than the first order of
/// the rounding of the products `A x`.
fn worse_than_no_change(a: &[Vec<f64>], b: &[f64], damping: f64, x: &[f64]) -> bool {
    let share = (b.len() + x.len() + 4) as f64 * f64::EPSILON;
    let (mut here, mut there) = (damping * x.iter().map(|x| x * x).sum::<f64>(), 0.0);
    for (row, b) in a.iter().zip(b) {
        let (mut unmet, mut size) = (-b, b.abs());
        for (a, x) in row.iter().zip(x) {
            unmet += a * x;
            size += (a * x).abs();
        }
        here += unmet * unmet;
        there += b * b + 2.0 * b.abs() * share * size;
    }
    here > there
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
    /// A number of the system, of its triangle or of its solution is not finite.
    NotFinite,
    /// A diagonal entry of the triangle is too small: the damped system is ill-conditioned.
    IllConditioned {
        /// The row whose pivot failed.
        row: usize,
    },
    /// What the rounding made of the solution is worse than no change at all.
    Worse,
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
            Self::Worse => "regularized_worse",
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
            Self::Worse => {
                f.write_str("the damped fit is lost to rounding: no change would be better")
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

    /// The largest error of `x` as a share of the largest value of `want`.
    fn error(x: &[f64], want: &[f64]) -> f64 {
        assert_eq!(x.len(), want.len());
        let most = want.iter().fold(0.0, |m: f64, w| m.max(w.abs()));
        let off = x.iter().zip(want).map(|(x, w)| (x - w).abs());
        off.fold(0.0, f64::max) / most
    }

    #[test]
    fn equal_conditions_give_the_least_change() {
        // `rows` times `v (x_1 + .. + x_n) = 1`: every value is `1 / (n v + damping / (rows v))`
        for (columns, rows, v) in [
            (2, 3, 700.0),
            (2, 3, 1000.0),
            (2, 3, 50.0_f64.sqrt()),
            (6, 100, (100.0_f64 / 6.0).sqrt()),
            (48, 2304, (100.0_f64 / 48.0).sqrt()),
            (48, 40, (100.0_f64 / 48.0).sqrt()),
        ] {
            let x = damped_least_squares(
                &vec![vec![v; columns]; rows],
                &vec![1.0; rows],
                columns,
                1e-10,
            )
            .expect("a fit");
            let want = 1.0 / (columns as f64 * v + 1e-10 / (rows as f64 * v));
            let off = error(&x, &vec![want; columns]);
            assert!(off < 1e-11, "{columns} {rows} {v}: {off}");
        }
    }

    #[test]
    fn conditions_repeated_in_ten_directions_give_the_least_change() {
        let directions: Vec<Vec<f64>> = (0..10)
            .map(|i| {
                let row: Vec<f64> = (0..48)
                    .map(|j| f64::from((i * i * 7 + j * 13 + i * j * 5 + j * j * 3) % 11) - 5.0)
                    .collect();
                let length = row.iter().map(|x| x * x).sum::<f64>().sqrt();
                row.iter().map(|x| x * 10.0 / length).collect()
            })
            .collect();
        // the shares of the ten rows in the exact answer, from a solve in fractions: the same to
        // 2e-11 for each count below
        let shares = [
            -0.060_685_981_583,
            0.339_234_525_585,
            0.639_167_878_271,
            0.606_421_439_788,
            0.405_531_852_206,
            -0.015_266_350_342,
            0.672_186_509_223,
            0.761_861_680_172,
            -0.633_787_577_779,
            0.268_324_361_287,
        ];
        let want: Vec<f64> = (0..48)
            .map(|j| directions.iter().zip(shares).map(|(d, s)| d[j] * s).sum())
            .collect();
        // 48 conditions are the last that are solved in the row space
        for count in [10, 40, 47, 48, 49, 240, 2000] {
            let mut rows: Vec<Vec<f64>> = directions.iter().cycle().take(count).cloned().collect();
            let mut rhs: Vec<f64> = (1..=10).map(f64::from).cycle().take(count).collect();
            let x = damped_least_squares(&rows, &rhs, 48, 1e-10).expect("a fit");
            let off = error(&x, &want);
            assert!(off < 1e-10, "{count}: {off}");
            // conditions or unknowns with no coefficient change nothing but the space it is solved in
            let mut unknowns = 48;
            if count <= 48 {
                rows.resize(49, vec![0.0; 48]);
                rhs.resize(49, 0.0);
            } else if count <= MAX_COLUMNS {
                unknowns = count;
                for row in &mut rows {
                    row.resize(count, 0.0);
                }
            } else {
                continue;
            }
            let other = damped_least_squares(&rows, &rhs, unknowns, 1e-10).expect("a fit");
            assert!(other[48..].iter().all(|x| *x == 0.0));
            let off = error(&other[..48], &x);
            assert!(off < 1e-10, "{count}, the two spaces: {off}");
        }
    }

    /// Coefficients far below the root of the damping: the answer is almost `Aᵀ b / damping`.
    #[test]
    fn coefficients_below_the_damping_keep_their_digits() {
        // (`AᵀA` is at most 14 v² beside the damping)
        for (v, most) in [(1e-8, 2e-5), (1e-12, 1e-12), (1e-100, 1e-14)] {
            let rows = [vec![v, 2.0 * v], vec![3.0 * v, -v], vec![v, v]];
            for (unknowns, count) in [(2, 3), (2, 2)] {
                let b = [1.0, -0.5, 0.25];
                let x = damped_least_squares(&rows[..count], &b[..count], unknowns, 1e-10)
                    .expect("a fit");
                let want: Vec<f64> = (0..unknowns)
                    .map(|j| (0..count).map(|i| rows[i][j] * b[i]).sum::<f64>() / 1e-10)
                    .collect();
                let off = error(&x, &want);
                assert!(off < most, "{v} {count}: {off}");
            }
        }
    }

    /// Coefficients so large that nothing of what tells the conditions apart is left above their
    /// rounding are refused and not answered by that rounding.
    #[test]
    fn coefficients_that_hide_the_others_are_ill_conditioned() {
        // one unknown in every condition: in the row space each column is `v` and little else
        let wide = |v: f64| vec![vec![v, 1.0, 2.0], vec![v, 3.0, 1.0], vec![v, -1.0, 4.0]];
        // one condition over every unknown, in the column space
        let tall = |v: f64| vec![vec![v, v], vec![1.0, 2.0], vec![3.0, 1.0]];
        let b = [1.0, 2.0, 3.0];
        let x = damped_least_squares(&wide(1e3), &b, 3, 1e-10).expect("a fit");
        for (row, want) in wide(1e3).iter().zip(b) {
            let got: f64 = row.iter().zip(&x).map(|(a, x)| a * x).sum();
            assert!((got - want).abs() < 1e-6, "{got}");
        }
        for v in [1e20, 1e100] {
            for (rows, unknowns) in [(wide(v), 3), (tall(v), 2)] {
                let got = damped_least_squares(&rows, &b, unknowns, 1e-10);
                assert!(
                    matches!(got, Err(RegularizedError::IllConditioned { .. })),
                    "{v} {unknowns}: {got:?}"
                );
            }
        }
    }

    /// `|A x - b|² + damping |x|²`.
    fn objective(rows: &[Vec<f64>], b: &[f64], damping: f64, x: &[f64]) -> f64 {
        let unmet = rows.iter().zip(b).map(|(row, b)| predicted(row, x) - b);
        unmet.map(|r| r * r).sum::<f64>() + damping * x.iter().map(|x| x * x).sum::<f64>()
    }

    fn predicted(row: &[f64], x: &[f64]) -> f64 {
        row.iter().zip(x).map(|(a, x)| a * x).sum()
    }

    /// The same condition twice with two targets is met half way, whichever comes first, and no
    /// unknown that it does not use moves.
    #[test]
    fn repeated_conditions_with_two_targets_are_met_half_way() {
        for v in [1.0, 7.0, 100.0, 514.0, 700.0, 1e3, 1e4, 1e5, 1e6] {
            for unused in [0, 1] {
                // two rows are solved in the row space, four and two unknowns in the column space
                for count in [2, 4] {
                    let mut row = vec![v, v];
                    row.resize(2 + unused, 0.0);
                    let rows = vec![row; count];
                    for targets in [[0.0, 1.0], [1.0, 0.0], [1.0, 1.0]] {
                        let b: Vec<f64> = targets.into_iter().cycle().take(count).collect();
                        let x = damped_least_squares(&rows, &b, 2 + unused, 1e-10).expect("a fit");
                        let want = (targets[0] + targets[1]) / 2.0;
                        let got = predicted(&rows[0], &x);
                        let what = format!("{v} {unused} {count} {targets:?}: {x:?}");
                        // (the damping takes `1e-10 / (4 v²)` of it at most)
                        assert!((got - want).abs() < 1e-10, "{what}");
                        assert!(x[2..].iter().all(|x| *x == 0.0), "{what}");
                        let unmet = objective(&rows, &b, 1e-10, &x);
                        let least = count as f64 * want * (1.0 - want);
                        assert!((unmet - least).abs() < 1e-8, "{what}");
                    }
                }
            }
        }
    }

    /// One condition 1e100 times the other: the rounding of `x` is far more there than what is
    /// gained.
    #[test]
    fn an_answer_worse_than_no_change_is_refused() {
        let (rows, b) = (vec![vec![1e100, 3e99], vec![1.0, -2.0]], [0.3, 0.7]);
        let b_squared = 0.3 * 0.3 + 0.7 * 0.7;
        for x in [[1e-100, -0.35], [0.15, 0.5]] {
            assert!(worse_than_no_change(&rows, &b, 1e-10, &x));
            assert!(objective(&rows, &b, 1e-10, &x) > b_squared);
        }
        assert!(!worse_than_no_change(&rows, &b, 1e-10, &[0.0, 0.0]));
        assert!(!worse_than_no_change(&rows, &b, 1e-10, &[0.0, 1e-120]));
        let got = damped_least_squares(&rows, &b, 2, 1e-10);
        assert_eq!(got, Err(RegularizedError::Worse));
    }
}
