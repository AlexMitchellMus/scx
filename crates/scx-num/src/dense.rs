// Written for solidcorex. Apache-2.0.
//! Two dense solvers for small systems that are not square: every solution of `A x = b`
//! ([`affine_solutions`], elimination with complete pivoting) and the least squares solution
//! of an overdetermined one ([`least_squares`], Householder QR; [`triangular_factor`] its
//! triangle, for several over one matrix). The two solves follow solidcore's
//! (`blend_setback.rs`, `affine_solutions` and `least_squares`). The square solves are
//! [`crate::matrix`]'s.

use crate::limits::fits;
use crate::matrix::Matrix;
use crate::wide::{Number, Wide};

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
/// `tolerance` of the largest). The entries may have any size: products of them that leave the
/// range are taken in [`Wide`].
#[must_use]
pub fn least_squares(a: &Matrix, b: &[f64], tolerance: f64) -> Option<Vec<f64>> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || b.len() != m {
        return None;
    }
    let plain = in_products_range(a.as_slice()) && in_products_range(b);
    let usable = plain || (finite(a.as_slice()) && finite(b));
    if !usable {
        return None;
    }
    // the columns, the right-hand side last
    let mut columns = columns_of(a);
    columns.push(b.to_vec());
    let mut system = Reduction::new(columns, n);
    if plain && system.solve(tolerance)? {
        return system.solution();
    }
    let mut system = system.widened();
    system.solve(tolerance)?;
    let x: Vec<f64> = system.solution()?.into_iter().map(Wide::double).collect();
    finite(&x).then_some(x)
}

/// The upper triangle `R` of `A`'s QR factors, square: `|R x| = |A x|` for every `x`, so a
/// least squares over the rows of `A` is one over the rows of `R`. `None` for fewer rows than
/// columns, for no columns, and where a value of `A` or `R` is not finite. The entries may have
/// any size, as in [`least_squares`]; a value of `R` below the range of the doubles is rounded
/// to one of them, or to 0.
#[must_use]
pub fn triangular_factor(a: &Matrix) -> Option<Matrix> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || n == 0 {
        return None;
    }
    let plain = in_products_range(a.as_slice());
    if !plain && !finite(a.as_slice()) {
        return None;
    }
    let mut system = Reduction::new(columns_of(a), n);
    let out = if plain && system.reflect()? {
        system.triangle(|x| x)?
    } else {
        let mut system = system.widened();
        system.reflect()?;
        let out = system.triangle(Wide::double)?;
        if !finite(&out) {
            return None;
        }
        out
    };
    Matrix::from_row_major(n, n, out).ok()
}

fn columns_of(a: &Matrix) -> Vec<Vec<f64>> {
    let n = a.num_columns();
    (0..n)
        .map(|j| {
            // perf: `skip(j)` in place of the slice costs a small system 3%
            let from = a.as_slice().get(j..).unwrap_or_default();
            from.iter().step_by(n).copied().collect()
        })
        .collect()
}

/// The numbers a [`Reduction`] is made in.
trait Reduced: Number {
    /// Whether `self`, the sum of the squares of a column, is large enough to reflect with.
    fn squares_hold(self) -> bool;
    /// Whether the products of `self`, a value of the solution, with the triangle hold.
    fn products_hold(self) -> bool;
}

/// `2^-R` and `2^R`, `R` = 350: a reduction starts in doubles where every entry of its columns
/// is 0 or of a size between them, and goes on in doubles while a column that it reflects with
/// has a length of at least `2^-R` too.
///
/// No product that counts then leaves the range. A matrix has at most `2^27` values
/// ([`crate::limits::MAX_ALLOC_BYTES`]), so at most `2^14` columns, and a reflection keeps
/// lengths but for rounding:
/// - a column stays below `2^(R + 15)`, a sum of products below `2^(2 R + 33)`, and the factor
///   of a reflection below `2^(2 R + 17)`: nothing overflows;
/// - a product that underflows is off by `2^-1075`. Over a column, divided by the square of a
///   reflection's vector and times that vector, this is less than `2^(27 - 1074 + R)`, and after
///   all reflections less than `2^(R - 1033)`. A column that is not 0 was at least `2^-R` long,
///   so it moves by less than `2^(2 R - 1033) = 2^-333` of its length, against `2^-53` for one
///   rounding. The products of the back substitution move the right-hand side by less still.
const PRODUCTS_RANGE: [u64; 2] = [(1023 - 350) << 52, (1023 + 350) << 52];

/// Whether every value is 0 or of a size in [`PRODUCTS_RANGE`].
fn in_products_range(x: &[f64]) -> bool {
    let [least, most] = PRODUCTS_RANGE;
    // perf: no branch and no comparison a value. The top bit is set in the first term for a
    // size above `most`, and in the second for one below `least` that is not 0.
    let outside = x.iter().fold(0, |all, x| {
        let size = x.abs().to_bits();
        all | (size + (i64::MAX as u64 - most)) | (size.wrapping_sub(least) & !size.wrapping_sub(1))
    });
    outside >> 63 == 0
}

impl Reduced for f64 {
    #[inline]
    fn squares_hold(self) -> bool {
        // 2^-700
        const LEAST: f64 = f64::from_bits((1023 - 700) << 52);
        self >= LEAST
    }
    #[inline]
    fn products_hold(self) -> bool {
        // 2^600: a product with the triangle is below 2^965, and so is a sum of 2^14 of them
        const MOST: f64 = f64::from_bits((1023 + 600) << 52);
        self.abs() <= MOST
    }
}

impl Reduced for Wide {
    fn squares_hold(self) -> bool {
        // one not finite is carried on, and the result refused
        !self.is_zero()
    }
    fn products_hold(self) -> bool {
        true
    }
}

/// A Householder QR under way, by columns. In doubles it stops where a value would leave their
/// range, and [`Self::widened`] goes on from there: no step is done twice.
struct Reduction<T> {
    /// The columns to reduce and, for a solve, the right-hand side last. The rows of the
    /// triangle above its diagonal are left in them.
    columns: Vec<Vec<T>>,
    /// The triangle's diagonal, for the columns done.
    diagonal: Vec<T>,
    /// How many of the columns are to be reduced.
    count: usize,
    /// How many values of the solution are still to be found, from the last; it takes the
    /// place of the right-hand side.
    left: usize,
}

impl<T: Reduced> Reduction<T> {
    fn new(columns: Vec<Vec<T>>, count: usize) -> Self {
        Self {
            columns,
            diagonal: Vec::with_capacity(count),
            count,
            left: count,
        }
    }

    /// The reflections that clear the columns below their diagonal, each applied to every
    /// column after its own. A zero column is left as it is, its diagonal zero. `Some(false)`
    /// before a column whose squares the numbers do not hold.
    fn reflect(&mut self) -> Option<bool> {
        for k in self.diagonal.len()..self.count {
            let (done, rest) = self.columns.split_at_mut_checked(k + 1)?;
            let column = done.last_mut()?.get_mut(k..)?;
            let squares = column.iter().map(|&x| x * x).sum::<T>();
            if !squares.squares_hold() {
                if column.iter().any(|x| !x.is_zero()) {
                    return Some(false);
                }
                self.diagonal.push(T::ZERO);
                continue;
            }
            let size = squares.root();
            // reflected onto the first axis, away from the column so that nothing cancels
            let first = column.first_mut()?;
            let to = if first.above(T::ZERO) { -size } else { size };
            *first = *first - to;
            let square = column.iter().map(|&x| x * x).sum::<T>();
            for other in rest {
                let other = other.get_mut(k..)?;
                let along = column.iter().zip(&*other).map(|(&v, &x)| v * x).sum::<T>();
                let s = T::TWO * along / square;
                for (x, &v) in other.iter_mut().zip(&*column) {
                    *x = *x - s * v;
                }
            }
            self.diagonal.push(to);
        }
        Some(true)
    }

    /// The least squares solution in place of the last column: `None` where the columns are
    /// dependent by `tolerance`, `Some(false)` where a value leaves the numbers' range.
    fn solve(&mut self, tolerance: f64) -> Option<bool>
    where
        T: From<f64>,
    {
        if self.diagonal.len() < self.count && !self.reflect()? {
            return Some(false);
        }
        let size = |d: T| if T::ZERO.above(d) { -d } else { d };
        let largest = self.diagonal.iter().fold(T::ZERO, |m, &d| {
            let d = size(d);
            if d.above(m) { d } else { m }
        });
        let least = T::from(tolerance) * largest;
        if !self.diagonal.iter().all(|&d| size(d).above(least)) {
            return None;
        }
        let (x, columns) = self.columns.split_last_mut()?;
        while let Some(k) = self.left.checked_sub(1) {
            let (before, here) = x.split_at_mut_checked(k)?;
            let here = here.first_mut()?;
            let value = *here / *self.diagonal.get(k)?;
            if !value.products_hold() {
                return Some(false);
            }
            *here = value;
            for (b, &r) in before.iter_mut().zip(columns.get(k)?) {
                *b = *b - r * value;
            }
            self.left = k;
        }
        Some(true)
    }

    /// The solution that [`Self::solve`] left.
    fn solution(mut self) -> Option<Vec<T>> {
        let mut x = self.columns.pop()?;
        x.truncate(self.count);
        Some(x)
    }

    /// The triangle that [`Self::reflect`] left, square, by rows, zero below its diagonal.
    fn triangle(&self, double: impl Fn(T) -> f64) -> Option<Vec<f64>> {
        let n = self.count;
        let mut out = vec![0.0; n * n];
        for (i, (row, &d)) in out.chunks_mut(n).zip(&self.diagonal).enumerate() {
            *row.get_mut(i)? = double(d);
            for (x, column) in row.iter_mut().zip(&self.columns).skip(i + 1) {
                *x = double(*column.get(i)?);
            }
        }
        Some(out)
    }
}

impl Reduction<f64> {
    /// The same reduction at the same step, its numbers without a limit to their exponent.
    #[cold]
    fn widened(self) -> Reduction<Wide> {
        let wide = |x: Vec<f64>| x.into_iter().map(Wide::from).collect::<Vec<_>>();
        Reduction {
            columns: self.columns.into_iter().map(wide).collect(),
            diagonal: wide(self.diagonal),
            count: self.count,
            left: self.left,
        }
    }
}

/// Whether `sum`, a rounded sum of squares, lost nothing to the range: it is in
/// `[2^-960, 2^1020]`, so far above the least number that a square rounded to a subnormal one
/// does not count.
pub(crate) fn squares_hold(sum: f64) -> bool {
    const LEAST: f64 = f64::from_bits((1023 - 960) << 52);
    const MOST: f64 = f64::from_bits((1023 + 1020) << 52);
    (LEAST..=MOST).contains(&sum)
}

/// A power of two that takes a finite `largest` above 0 into `[2^-51, 4)`, and into `[1, 2)`
/// where it is normal and below `2^1023`: the squares of values up to `largest` then have a
/// sum in the range. It is finite and above 0 for each `largest`.
pub(crate) fn unit_scale(largest: f64) -> f64 {
    let exponent = (largest.to_bits() >> 52) & 0x7ff;
    f64::from_bits(2046_u64.saturating_sub(exponent).max(1) << 52)
}

/// Whether every value is finite.
fn finite(x: &[f64]) -> bool {
    // perf: no branch a value; a step past the largest finite value's bits sets the top bit
    const STEP: u64 = 1 << 52;
    let seen = x.iter().fold(0, |m, x| m | (x.abs().to_bits() + STEP));
    seen >> 63 == 0
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use crate::rational::scale_by_pow2;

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
        let x = least_squares(&wide, &[0.0, p(1000)], 1e-12).unwrap();
        assert_eq!(x, [p(-675)]);
        assert_eq!(triangular_factor(&wide).unwrap().as_slice(), [-p(600)]);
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

    /// Systems whose entries, or whose values on the way, are too far apart for a power of two
    /// a column: a scale would erase one of them.
    #[test]
    fn entries_far_apart_are_all_kept() {
        let p = |e: i64| scale_by_pow2(1.0, e);
        for (a, b, want) in [
            // the second column asks for a scale, and the first has no exact one
            (
                [p(286), 0.0, p(-740) / 3.0, p(-500)],
                [p(286), p(-500)],
                [1.0, 1.0],
            ),
            // a right-hand side of two sizes
            (
                [p(-600), 0.0, 0.0, 1.75 * p(-600)],
                [1.0, p(-1074)],
                [p(600), p(-474) / 1.75],
            ),
            ([p(-537), 0.0, 0.0, p(538)], [p(-537), 0.0], [1.0, 0.0]),
            // every entry within `2^350`, and the second column `2^-900` long once reduced
            ([p(300), p(-300), p(-300), 0.0], [p(-300), 0.0], [0.0, 1.0]),
            // the same, and a product of the back substitution past the range
            (
                [p(345), p(345), 0.0, p(-345)],
                [0.0, p(345)],
                [-p(690), p(690)],
            ),
        ] {
            let x = least_squares(&matrix(2, 2, &a), &b, 0.0).unwrap();
            for (x, want) in x.iter().zip(want) {
                assert!((x - want).abs() <= 1e-15 * want.abs(), "{a:?}: {x:e}");
            }
        }
        // the small entry of the right-hand side is the whole solution
        let a = matrix(2, 1, &[1.5 * p(510), 0.0]);
        let x = least_squares(&a, &[p(-400), p(700)], 1e-12).unwrap();
        assert!((x[0] / (p(-910) / 1.5) - 1.0).abs() < 1e-15, "{x:?}");
        for (a, want) in [
            ([p(100), 0.0, p(-1000), p(-500)], [p(100), 0.0, p(-500)]),
            ([p(300), p(-300), p(-300), 0.0], [p(300), p(-300), p(-900)]),
        ] {
            let r = triangular_factor(&matrix(2, 2, &a)).unwrap();
            let r = r.as_slice();
            assert_eq!([r[0].abs(), r[3].abs()], [want[0], want[2]]);
            assert!(
                (r[1].abs() - want[1]).abs() <= 1e-300 && r[2] == 0.0,
                "{r:?}"
            );
        }
    }

    /// A system at another power of two has the same solution, and the same triangle at that
    /// power, bit for bit: in doubles, in [`Wide`], and where it goes from one to the other.
    #[test]
    fn a_power_of_two_changes_no_bit() {
        let a = [
            0.3, -1.7, 0.9, 2.1, 0.7, -0.4, -1.1, 0.2, 5.3, 0.6, -2.9, 1.3,
        ];
        let b = [1.9, -0.8, 0.1, 2.7];
        let at = |x: &[f64], e| -> Vec<f64> { x.iter().map(|x| scale_by_pow2(*x, e)).collect() };
        let x = least_squares(&matrix(4, 3, &a), &b, 1e-12).unwrap();
        let r = triangular_factor(&matrix(4, 3, &a)).unwrap();
        for e in (-1000..=1000).step_by(10).chain(340..=360) {
            let m = matrix(4, 3, &at(&a, e));
            assert_eq!(least_squares(&m, &at(&b, e), 1e-12).unwrap(), x, "2^{e}");
            let scaled = triangular_factor(&m).unwrap();
            assert_eq!(scaled.as_slice(), at(r.as_slice(), e), "2^{e}");
        }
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
        for a in [&[f64::MAX; 2][..], &[1.0, f64::MAX, 1.0, f64::MAX]] {
            assert_eq!(triangular_factor(&matrix(2, a.len() / 2, a)), None);
        }
    }
}
