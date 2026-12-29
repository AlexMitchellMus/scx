// Written for solidcorex. Apache-2.0.
//! Two dense solvers for small systems that are not square: every solution of `A x = b`
//! ([`affine_solutions`], elimination with complete pivoting) and the least squares solution
//! of an overdetermined one ([`least_squares`], Householder QR; [`triangular_factor`] its
//! triangle, for several over one matrix). The two solves follow solidcore's
//! (`blend_setback.rs`, `affine_solutions` and `least_squares`). The square solves are
//! [`crate::matrix`]'s.

use crate::limits::fits;
use crate::matrix::Matrix;
use crate::rational::scale_by_pow2;

/// A pivot at most this, in rows scaled to a largest entry of 1, is none: the rows left are
/// combinations of those before them (solidcore's).
const PIVOT_FLOOR: f64 = 1.0e-10;

/// The solutions of `A x = b`: `origin + Σ y_k directions[k]` for every `y`.
#[derive(Debug, Clone, PartialEq)]
pub struct AffineSolutions {
    /// One solution, with every free unknown zero.
    pub origin: Vec<f64>,
    /// A basis of the solutions of `A x = 0`: one per free unknown, as many as the unknowns
    /// less the rank.
    pub directions: Vec<Vec<f64>>,
}

/// Every solution of `A x = b`, by elimination with complete pivoting on the rows scaled to
/// a largest entry of 1: `None` where the equations left without a pivot miss by more than
/// `tolerance` (in those rows' scale), where `A` has no columns, where `b` is not as long as
/// `A` has rows, where a value of `A`, `b` or the solutions is not finite, or where the
/// directions are too large to store ([`crate::limits::MAX_ALLOC_BYTES`]).
#[must_use]
#[allow(clippy::neg_cmp_op_on_partial_ord)] // a NaN is refused
pub fn affine_solutions(a: &Matrix, b: &[f64], tolerance: f64) -> Option<AffineSolutions> {
    let n = a.num_columns();
    if n == 0 || b.len() != a.num_rows() || !finite(a.as_slice()) || !finite(b) {
        return None;
    }
    // the directions of `free` unknowns, or `origin` alone
    let too_large = |free: usize| !n.checked_mul(free.max(1)).is_some_and(fits::<f64>);
    // at least `n` less the rows are free
    if too_large(n.saturating_sub(a.num_rows())) {
        return None;
    }
    // each row with its right-hand side last
    let mut rows: Vec<Vec<f64>> = a
        .as_slice()
        .chunks(n)
        .zip(b)
        .map(|(row, &rhs)| {
            let size = row.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let by = if size > 0.0 { size } else { 1.0 };
            row.iter().chain([&rhs]).map(|x| x / by).collect()
        })
        .collect();
    let mut unknowns: Vec<usize> = (0..n).collect();
    let mut rank = 0;
    while rank < rows.len() && rank < n {
        let mut best = PIVOT_FLOOR;
        let mut at = None;
        for (i, row) in rows.iter().enumerate().skip(rank) {
            for (j, x) in row.iter().enumerate().take(n).skip(rank) {
                if x.abs() > best {
                    best = x.abs();
                    at = Some((i, j));
                }
            }
        }
        let Some((i, j)) = at else {
            break;
        };
        rows.swap(i, rank);
        if j != rank {
            for row in &mut rows {
                row.swap(j, rank);
            }
            unknowns.swap(j, rank);
        }
        let pivot = rows.get(rank)?.clone();
        let lead = *pivot.get(rank)?;
        for (i, row) in rows.iter_mut().enumerate() {
            let f = *row.get(rank)? / lead;
            if i == rank || f == 0.0 {
                continue;
            }
            for (x, p) in row.iter_mut().zip(&pivot).skip(rank) {
                *x -= f * p;
            }
        }
        rank += 1;
    }
    for row in rows.iter().skip(rank) {
        if !(row.last()?.abs() <= tolerance) {
            return None;
        }
    }
    // dependent rows leave more unknowns free
    if too_large(n - rank) {
        return None;
    }
    // row i, i below the rank: `a_ii x_i + Σ a_if x_f = b_i` over the free unknowns f
    let solved = |from: &dyn Fn(&[f64]) -> Option<f64>| -> Option<Vec<f64>> {
        let mut x = vec![0.0; n];
        for (i, row) in rows.iter().enumerate().take(rank) {
            *x.get_mut(*unknowns.get(i)?)? = from(row)? / row.get(i)?;
        }
        Some(x)
    };
    let origin = solved(&|row| row.last().copied())?;
    let mut directions = Vec::with_capacity(n - rank);
    for f in rank..n {
        let mut z = solved(&|row| row.get(f).map(|x| -x))?;
        *z.get_mut(*unknowns.get(f)?)? = 1.0;
        directions.push(z);
    }
    (finite(&origin) && directions.iter().all(|z| finite(z)))
        .then_some(AffineSolutions { origin, directions })
}

/// The `x` at which `|A x - b|` is least, by Householder QR: `None` for fewer rows than
/// columns, for a `b` not as long as `A` has rows, where a value of `A`, `b` or `x` is not
/// finite, and where `A`'s columns are dependent (a diagonal entry of the triangle at most
/// `tolerance` of the largest). The squares of the entries may leave the range, but not where
/// one column (or `b`) also has entries too far apart for one scale (about 2^1022).
#[must_use]
pub fn least_squares(a: &Matrix, b: &[f64], tolerance: f64) -> Option<Vec<f64>> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || b.len() != m || !finite(a.as_slice()) || !finite(b) {
        return None;
    }
    // the columns, the right-hand side last
    let columns = || {
        let mut columns = columns_of(a);
        columns.push(b.to_vec());
        columns
    };
    let mut plain = columns();
    if let Some(diagonal) = reflect(&mut plain, n, Squares::InRange) {
        if !independent(&diagonal, tolerance) {
            return None;
        }
        if let Some(x) = back_substitute(plain, &diagonal) {
            return Some(x);
        }
    }
    // A value left the range: the same with every column, `b` too, at a largest entry in
    // `[1, 2)`. `A_j = 2^p_j C_j` and `b = 2^q c`, so `C y = c` has `y_j = 2^(p_j - q) x_j`.
    let mut columns = columns();
    let mut powers = to_unit_size(&mut columns)?;
    let diagonal = reflect(&mut columns, n, Squares::Any)?;
    let q = powers.pop()?;
    // the lengths against the largest power, so that none overflows
    let top = powers.iter().copied().max().unwrap_or(0);
    let lengths: Vec<f64> = diagonal
        .iter()
        .zip(&powers)
        .map(|(&d, p)| scale_by_pow2(d, p - top))
        .collect();
    if !independent(&lengths, tolerance) {
        return None;
    }
    let mut x = back_substitute(columns, &diagonal)?;
    for (x, p) in x.iter_mut().zip(&powers) {
        *x = scale_by_pow2(*x, q - p);
    }
    finite(&x).then_some(x)
}

/// Whether every entry of a triangle's `diagonal` is above `tolerance` of the largest.
fn independent(diagonal: &[f64], tolerance: f64) -> bool {
    let largest = diagonal.iter().fold(0.0_f64, |m, d| m.max(d.abs()));
    diagonal.iter().all(|d| d.abs() > tolerance * largest)
}

/// The solution over the triangle of [`reflect`], the reduced right-hand side the last of
/// `columns`: `None` where it is not finite.
fn back_substitute(mut columns: Vec<Vec<f64>>, diagonal: &[f64]) -> Option<Vec<f64>> {
    let n = diagonal.len();
    let mut x = columns.pop()?;
    x.truncate(n);
    for k in (0..n).rev() {
        let (before, here) = x.split_at_mut(k);
        let value = here.first_mut()?;
        *value /= diagonal.get(k)?;
        for (b, r) in before.iter_mut().zip(columns.get(k)?) {
            *b -= r * *value;
        }
    }
    finite(&x).then_some(x)
}

/// The upper triangle `R` of `A`'s QR factors, square: `|R x| = |A x|` for every `x`, so a
/// least squares over the rows of `A` is one over the rows of `R`. `None` for fewer rows than
/// columns, for no columns, and where a value of `A`, the reduction or `R` is not finite. The
/// squares of the entries may leave the range as in [`least_squares`].
#[must_use]
pub fn triangular_factor(a: &Matrix) -> Option<Matrix> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || n == 0 || !finite(a.as_slice()) {
        return None;
    }
    let mut plain = columns_of(a);
    if let Some(diagonal) = reflect(&mut plain, n, Squares::InRange) {
        let out = triangle(&plain, &diagonal)?;
        if finite(&out) {
            return Matrix::from_row_major(n, n, out).ok();
        }
    }
    // a value left the range: the same with every column at a largest entry in `[1, 2)`
    let mut columns = columns_of(a);
    let powers = to_unit_size(&mut columns)?;
    let diagonal = reflect(&mut columns, n, Squares::Any)?;
    let mut out = triangle(&columns, &diagonal)?;
    for row in out.chunks_mut(n) {
        for (x, &p) in row.iter_mut().zip(&powers) {
            *x = scale_by_pow2(*x, p);
        }
    }
    if !finite(&out) {
        return None;
    }
    Matrix::from_row_major(n, n, out).ok()
}

/// The square triangle that [`reflect`] leaves, by rows, zero below its diagonal.
fn triangle(columns: &[Vec<f64>], diagonal: &[f64]) -> Option<Vec<f64>> {
    let n = diagonal.len();
    let mut out = vec![0.0; n * n];
    for (i, (row, &d)) in out.chunks_mut(n).zip(diagonal).enumerate() {
        *row.get_mut(i)? = d;
        for (x, column) in row.iter_mut().zip(columns).skip(i + 1) {
            *x = *column.get(i)?;
        }
    }
    Some(out)
}

fn columns_of(a: &Matrix) -> Vec<Vec<f64>> {
    let n = a.num_columns();
    (0..n)
        .map(|j| a.as_slice().iter().skip(j).step_by(n).copied().collect())
        .collect()
}

/// Householder's reflections that clear the first `count` columns below their diagonal,
/// applied to every column after each: the triangle's diagonal, its rows above the diagonal
/// left in the columns. A zero column is left as it is, its diagonal zero. `None` where a
/// column or a diagonal entry is not finite, and for [`Squares::InRange`] where the squares
/// of a column, or its products with another one, leave the range.
fn reflect(columns: &mut [Vec<f64>], count: usize, squares: Squares) -> Option<Vec<f64>> {
    // a column so small that its products with another one leave the range; a large one shows
    // in the result
    let tiny = |c: &Vec<f64>| {
        let sum = c.iter().map(|x| x * x).sum::<f64>();
        sum < LEAST_SQUARES_SUM && c.iter().any(|x| *x != 0.0)
    };
    if squares == Squares::InRange && columns.iter().any(tiny) {
        return None;
    }
    let mut diagonal = Vec::with_capacity(count);
    for k in 0..count {
        let (done, rest) = columns.split_at_mut_checked(k + 1)?;
        let column = done.last_mut()?.get_mut(k..)?;
        let mut sum = column.iter().map(|x| x * x).sum::<f64>();
        let (mut scale, mut again) = (1.0, 1.0);
        if !squares_hold(sum) {
            let largest = column.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            if largest == 0.0 && !sum.is_nan() {
                diagonal.push(0.0);
                continue;
            }
            if squares == Squares::InRange || !finite(column) {
                return None;
            }
            // A reflection does not change with the length of its vector. A subnormal column
            // needs the second step; for others it is 1, or 1/2 at the top.
            scale = unit_scale(largest);
            again = unit_scale(largest * scale);
            for x in &mut *column {
                *x = *x * scale * again;
            }
            sum = column.iter().map(|x| x * x).sum::<f64>();
        }
        let size = sum.sqrt();
        // reflected onto the first axis, away from the column so that nothing cancels
        let first = column.first_mut()?;
        let to = if *first > 0.0 { -size } else { size };
        *first -= to;
        let square = column.iter().map(|x| x * x).sum::<f64>();
        for other in rest {
            let other = other.get_mut(k..)?;
            let s = 2.0 * column.iter().zip(&*other).map(|(v, x)| v * x).sum::<f64>() / square;
            for (x, v) in other.iter_mut().zip(&*column) {
                *x -= s * v;
            }
        }
        diagonal.push(to / again / scale);
    }
    finite(&diagonal).then_some(diagonal)
}

/// What [`reflect`] does with a column whose squares leave the range.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Squares {
    /// It gives `None`.
    InRange,
    /// It scales the column by a power of two.
    Any,
}

/// `2^-960`: a sum of squares from here on is so far above the least number that a square
/// rounded to a subnormal one does not count.
const LEAST_SQUARES_SUM: f64 = f64::from_bits(63 << 52);

/// Whether `sum`, a rounded sum of squares, lost nothing to the range, and has room for the
/// square of a [`reflect`]ed column, which is up to 4 times as large.
pub(crate) fn squares_hold(sum: f64) -> bool {
    // 2^1020
    const MOST: f64 = f64::from_bits(2043 << 52);
    (LEAST_SQUARES_SUM..=MOST).contains(&sum)
}

/// Scales each column by a power of two to a largest entry in `[1, 2)`: the power `p` of
/// each, its values `2^p` times the scaled ones. A zero column is left as it is. `None` where
/// a column spans so much of the range that the scale would round an entry. The values are
/// finite.
fn to_unit_size(columns: &mut [Vec<f64>]) -> Option<Vec<i64>> {
    columns
        .iter_mut()
        .map(|column| {
            let largest = column.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            if largest == 0.0 {
                return Some(0);
            }
            let p = match largest.to_bits() >> 52 {
                0 => -1011 - i64::from(largest.to_bits().leading_zeros()),
                e => i64::try_from(e).unwrap_or(0) - 1023,
            };
            for x in column {
                let scaled = scale_by_pow2(*x, -p);
                if scale_by_pow2(scaled, p) != *x {
                    return None;
                }
                *x = scaled;
            }
            Some(p)
        })
        .collect()
}

/// A power of two that takes a finite `largest` above 0 into `[2^-51, 4)`, and into `[1, 2)`
/// where it is normal and below `2^1023`: the squares of values up to `largest` then have a
/// sum in the range. It is finite and above 0 for each `largest`.
pub(crate) fn unit_scale(largest: f64) -> f64 {
    let exponent = (largest.to_bits() >> 52) & 0x7ff;
    f64::from_bits(2046_u64.saturating_sub(exponent).max(1) << 52)
}

fn finite(x: &[f64]) -> bool {
    x.iter().all(|x| x.is_finite())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;

    fn matrix(rows: usize, cols: usize, data: &[f64]) -> Matrix {
        Matrix::from_row_major(rows, cols, data.to_vec()).unwrap()
    }

    fn times(a: &Matrix, x: &[f64]) -> Vec<f64> {
        a.as_slice()
            .chunks(a.num_columns())
            .map(|r| r.iter().zip(x).map(|(a, b)| a * b).sum())
            .collect()
    }

    /// Two independent equations and their sum in four unknowns: a rank of 2, so two
    /// directions, every solution meeting all three.
    #[test]
    fn dependent_equations_leave_the_free_unknowns_free() {
        let a = matrix(
            3,
            4,
            &[1.0, 2.0, -1.0, 3.0, 0.5, -1.0, 4.0, 1.0, 1.5, 1.0, 3.0, 4.0],
        );
        let b = [2.0, -1.0, 1.0];
        let s = affine_solutions(&a, &b, 1e-12).unwrap();
        assert_eq!(s.directions.len(), 2);
        for (p, q) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (-2.5, 7.0)] {
            let x: Vec<f64> = (0..4)
                .map(|i| s.origin[i] + p * s.directions[0][i] + q * s.directions[1][i])
                .collect();
            for (l, r) in times(&a, &x).iter().zip(&b) {
                assert!((l - r).abs() < 1e-13, "{l} {r}");
            }
        }
        // the third equation off by 1e-3 has no solution
        assert_eq!(affine_solutions(&a, &[2.0, -1.0, 1.001], 1e-9), None);
        assert_eq!(affine_solutions(&a, &[2.0, -1.0], 1e-9), None);
        assert_eq!(affine_solutions(&a, &[2.0, f64::NAN, 1.0], 1e-9), None);
    }

    /// A square system of full rank has its one solution, pivoting off a zero corner.
    #[test]
    fn a_full_rank_system_has_one_solution() {
        let a = matrix(2, 2, &[0.0, 2.0, 4.0, 1.0]);
        let s = affine_solutions(&a, &[6.0, 11.0], 1e-12).unwrap();
        assert!(s.directions.is_empty());
        assert!((s.origin[0] - 2.0).abs() < 1e-15 && (s.origin[1] - 3.0).abs() < 1e-15);
    }

    /// A line through four points by least squares: the closed form of the normal equations,
    /// the residual square to both columns.
    #[test]
    fn least_squares_fits_a_line() {
        let a = matrix(4, 2, &[1.0, 0.0, 1.0, 1.0, 1.0, 2.0, 1.0, 4.0]);
        let b = [1.0, 3.0, 2.0, 7.0];
        let x = least_squares(&a, &b, 1e-12).unwrap();
        // Σt = 7, Σt² = 21, Σb = 13, Σtb = 35: slope (4·35 - 7·13)/(4·21 - 49) = 49/35
        assert!((x[1] - 1.4).abs() < 1e-14 && (x[0] - 0.8).abs() < 1e-14);
        let r: Vec<f64> = times(&a, &x).iter().zip(&b).map(|(l, r)| l - r).collect();
        assert!(r.iter().sum::<f64>().abs() < 1e-14);
        // the second column twice the first; fewer rows than columns
        let dependent = matrix(3, 2, &[1.0, 2.0, 3.0, 6.0, -1.0, -2.0]);
        assert_eq!(least_squares(&dependent, &[1.0, 2.0, 3.0], 1e-12), None);
        assert_eq!(
            least_squares(&matrix(1, 2, &[1.0, 1.0]), &[1.0], 1e-12),
            None
        );
    }

    /// The triangle of a 5 x 3 matrix keeps the length of every combination of its columns,
    /// a zero column's too, and is zero below its diagonal.
    #[test]
    fn the_triangle_keeps_every_length() {
        let a = matrix(
            5,
            3,
            &[
                1.0, 2.0, 0.5, -1.0, 0.25, 3.0, 4.0, 1.0, 1.0, 0.0, -2.0, 1.5, 2.0, 2.0, -7.0,
            ],
        );
        let mut zero = a.as_slice().to_vec();
        for row in zero.chunks_mut(3) {
            row[1] = 0.0;
        }
        let length = |v: Vec<f64>| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for a in [a, matrix(5, 3, &zero)] {
            let r = triangular_factor(&a).unwrap();
            assert_eq!((r.num_rows(), r.num_columns()), (3, 3));
            for (i, row) in r.as_slice().chunks(3).enumerate() {
                assert!(row[..i].iter().all(|x| *x == 0.0));
            }
            for x in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.3, -2.0, 1.1]] {
                let (l, r) = (length(times(&a, &x)), length(times(&r, &x)));
                assert!((l - r).abs() <= 1e-14 * l.max(1.0), "{l} {r}");
            }
        }
        assert_eq!(triangular_factor(&matrix(1, 2, &[1.0, 1.0])), None);
    }

    /// Solutions past the range are refused, and a solution in the range is given.
    #[test]
    fn affine_solutions_past_the_range_are_refused() {
        for (a, b) in [(1e-10, 1e300), (5e-324, 1.0)] {
            assert_eq!(affine_solutions(&matrix(1, 1, &[a]), &[b], 1e-9), None);
        }
        // the elimination of this one gives a NaN
        let a = matrix(2, 2, &[1e-10, 1e-10, 1.0, -1.0]);
        assert_eq!(affine_solutions(&a, &[1e300, 1.0], 1e-9), None);
        let s = affine_solutions(&matrix(1, 1, &[5e-324]), &[5e-324], 1e-9).unwrap();
        assert_eq!(s.origin, [1.0]);
    }

    /// No equations leave every unknown free, and a basis too large to store is refused.
    #[test]
    fn a_basis_too_large_to_store_is_refused() {
        let s = affine_solutions(&matrix(0, 2, &[]), &[], 1e-9).unwrap();
        assert_eq!(s.directions, [[1.0, 0.0], [0.0, 1.0]]);
        for n in [1 << 20, usize::MAX] {
            assert_eq!(affine_solutions(&matrix(0, n, &[]), &[], 1e-9), None);
        }
        // `n (n - 2)` values fit and `n (n - 1)` do not: the two equations are dependent
        let n = 11_586;
        let zero = matrix(2, n, &vec![0.0; 2 * n]);
        assert_eq!(affine_solutions(&zero, &[0.0; 2], 1e-9), None);
    }

    /// Columns whose squares leave the range are solved; a solution past it is refused.
    #[test]
    fn least_squares_holds_at_any_size() {
        for size in [
            5e-324,
            1e-320,
            1e-200,
            1e-150,
            1e150,
            1e200,
            1e307,
            f64::MAX,
        ] {
            let x = least_squares(&matrix(1, 1, &[size]), &[size], 1e-12).unwrap();
            assert_eq!(x, [1.0], "{size:e}");
        }
        // subnormal on both sides, in one row and in two
        let u = f64::from_bits(1);
        for rows in [1, 2] {
            let a = matrix(rows, 1, &vec![28.0 * u; rows]);
            let x = least_squares(&a, &vec![u; rows], 1e-12).unwrap();
            assert!((x[0] * 28.0 - 1.0).abs() < 1e-15, "{x:?}");
        }
        // a right side whose products with the column leave the range, on each side of it
        let p = |e: i64| scale_by_pow2(1.0, e);
        for (a, b, want) in [
            (vec![p(-64)], vec![p(-1013)], p(-949)),
            (vec![p(200), p(-875)], vec![0.0, p(1000)], p(-275)),
            (vec![1.5 * p(-600)], vec![p(-1074)], p(-474) / 1.5),
            // the square of the column fits, and that of its reflection does not
            (vec![1.25 * p(511)], vec![p(34)], p(-477) / 1.25),
        ] {
            let x = least_squares(&matrix(a.len(), 1, &a), &b, 1e-12).unwrap();
            assert!((x[0] / want - 1.0).abs() < 1e-15, "{a:?}: {x:?}");
        }
        // no scale holds both entries of this column
        let wide = matrix(2, 1, &[p(600), p(-475)]);
        assert_eq!(least_squares(&wide, &[0.0, p(1000)], 1e-12), None);
        assert_eq!(triangular_factor(&wide), None);
        // columns of two sizes: one is dependent by `tolerance`, and none is without it
        let two = matrix(2, 2, &[1e-200, 0.0, 0.0, 1e-170]);
        assert_eq!(least_squares(&two, &[1e-200, 1e-170], 1e-12), None);
        let x = least_squares(&two, &[1e-200, 1e-170], 0.0).unwrap();
        assert_eq!(x, [1.0, 1.0]);
        for size in [1e-200, 1e200] {
            let a = [1.0, 0.0, 1.0, 1.0, 1.0, 2.0, 1.0, 4.0].map(|x| x * size);
            let b = [1.0, 3.0, 2.0, 7.0].map(|x| x * size);
            let x = least_squares(&matrix(4, 2, &a), &b, 1e-12).unwrap();
            assert!((x[1] - 1.4).abs() < 1e-14 && (x[0] - 0.8).abs() < 1e-14);
        }
        assert_eq!(
            least_squares(&matrix(1, 1, &[1e-150]), &[1e200], 1e-12),
            None
        );
    }

    /// The triangle of columns whose squares leave the range; one past it is refused.
    #[test]
    fn the_triangle_holds_at_any_size() {
        for size in [5e-324, 1e-200, 1e200, f64::MAX] {
            let r = triangular_factor(&matrix(1, 1, &[size])).unwrap();
            assert_eq!(r.as_slice(), [-size]);
        }
        let r = triangular_factor(&matrix(2, 1, &[3e200, 4e200])).unwrap();
        assert!((r.as_slice()[0] / -5e200 - 1.0).abs() < 1e-15);
        let long = matrix(2, 1, &[f64::MAX, f64::MAX]);
        assert_eq!(triangular_factor(&long), None);
    }
}
