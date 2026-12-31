// Written for solidcorex. Apache-2.0.
//! Two dense solvers for small systems that are not square: every solution of `A x = b`
//! ([`affine_solutions`], elimination with complete pivoting) and the least squares solution
//! of an overdetermined one ([`least_squares`], Householder QR; [`triangular_factor`] its
//! triangle, for several over one matrix). The two solves follow solidcore's
//! (`blend_setback.rs`, `affine_solutions` and `least_squares`). The square solves are
//! [`crate::matrix`]'s.

use crate::limits::fits;
use crate::matrix::Matrix;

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

/// Factored form of `A` from complete-pivoting Gauss-Jordan elimination, allowing multiple
/// right-hand sides `b` to be solved against `A x = b` while reusing the elimination and
/// null-space basis [`Self::directions`].
#[derive(Debug, Clone)]
pub struct AffineFactor {
    m: usize,
    n: usize,
    rank: usize,
    row_scales: Vec<f64>,
    row_swaps: Vec<usize>,
    unknowns: Vec<usize>,
    leads: Vec<f64>,
    /// Elimination multipliers per pivot step `r in 0..rank`, laid out as `rank` slices of
    /// length `m` (`f_cols[r * m + r] == 0.0`).
    f_cols: Vec<f64>,
    directions: Vec<Vec<f64>>,
}

impl AffineFactor {
    /// Factors `a` by complete-pivoting Gauss-Jordan elimination on rows scaled to a largest
    /// entry of 1. Returns `None` if `a` has no columns, contains non-finite values, or its
    /// null-space basis exceeds [`crate::limits::MAX_ALLOC_BYTES`].
    #[must_use]
    pub fn factor(a: &Matrix) -> Option<Self> {
        let (m, n) = (a.num_rows(), a.num_columns());
        if n == 0 || !finite(a.as_slice()) {
            return None;
        }
        let free = n.saturating_sub(m);
        if !n.checked_mul(free.max(1)).is_some_and(fits::<f64>) {
            return None;
        }
        let mut rows = vec![0.0_f64; m * n];
        let mut row_scales = vec![1.0_f64; m];
        for (i, (src, scale_slot)) in a.as_slice().chunks(n).zip(&mut row_scales).enumerate() {
            let size = src.iter().fold(0.0_f64, |mx, x| mx.max(x.abs()));
            let by = if size > 0.0 { size } else { 1.0 };
            *scale_slot = by;
            let dst = rows.get_mut(i * n..(i + 1) * n)?;
            for (d, &x) in dst.iter_mut().zip(src) {
                *d = x / by;
            }
        }
        let mut pivot = vec![0.0_f64; n];
        let mut unknowns: Vec<usize> = (0..n).collect();
        let mut row_swaps: Vec<usize> = Vec::with_capacity(m.min(n));
        let mut f_cols: Vec<f64> = Vec::new();
        let mut rank = 0;
        while rank < m && rank < n {
            let mut best = PIVOT_FLOOR;
            let mut at = None;
            for i in rank..m {
                let row = rows.get(i * n..(i + 1) * n)?;
                for (j_off, &x) in row.get(rank..)?.iter().enumerate() {
                    let ax = x.abs();
                    if ax > best {
                        best = ax;
                        at = Some((i, rank + j_off));
                    }
                }
            }
            let Some((i, j)) = at else {
                break;
            };
            row_swaps.push(i);
            if i != rank {
                let (head, tail) = rows.split_at_mut(i * n);
                let r1 = head.get_mut(rank * n..(rank + 1) * n)?;
                let r2 = tail.get_mut(..n)?;
                r1.swap_with_slice(r2);
            }
            if j != rank {
                for row in rows.chunks_exact_mut(n) {
                    row.swap(j, rank);
                }
                unknowns.swap(j, rank);
            }
            pivot.copy_from_slice(rows.get(rank * n..(rank + 1) * n)?);
            let lead = *pivot.get(rank)?;
            let piv_tail = pivot.get(rank..)?;
            let mut f_col = vec![0.0_f64; m];
            for (ri, row) in rows.chunks_exact_mut(n).enumerate() {
                let f = *row.get(rank)? / lead;
                if ri == rank || f == 0.0 {
                    continue;
                }
                if let Some(slot) = f_col.get_mut(ri) {
                    *slot = f;
                }
                for (x, &p) in row.get_mut(rank..)?.iter_mut().zip(piv_tail) {
                    *x -= f * p;
                }
            }
            f_cols.extend(f_col);
            rank += 1;
        }
        let mut leads = Vec::with_capacity(rank);
        for i in 0..rank {
            leads.push(*rows.get(i * n + i)?);
        }
        if !n.checked_mul(n - rank).is_some_and(fits::<f64>) {
            return None;
        }
        let mut directions = Vec::with_capacity(n - rank);
        for f in rank..n {
            let mut z = vec![0.0_f64; n];
            for (i, &lead) in leads.iter().enumerate() {
                *z.get_mut(*unknowns.get(i)?)? = -rows.get(i * n + f)? / lead;
            }
            *z.get_mut(*unknowns.get(f)?)? = 1.0;
            if !finite(&z) {
                return None;
            }
            directions.push(z);
        }
        Some(Self {
            m,
            n,
            rank,
            row_scales,
            row_swaps,
            unknowns,
            leads,
            f_cols,
            directions,
        })
    }

    /// Basis of the null space of `A` (`A z = 0`).
    #[must_use]
    pub fn directions(&self) -> &[Vec<f64>] {
        &self.directions
    }

    /// Number of columns of `A`.
    #[must_use]
    pub const fn num_columns(&self) -> usize {
        self.n
    }

    /// Solves `A x = b` for a particular solution `origin` (with every free unknown zero).
    /// Returns `None` if `b` has the wrong length, contains non-finite values, or misses any
    /// remaining dependent equation by more than `tolerance` (in the row-scaled coordinates).
    #[must_use]
    #[allow(clippy::neg_cmp_op_on_partial_ord)] // a NaN is refused
    pub fn solve(&self, b: &[f64], tolerance: f64) -> Option<Vec<f64>> {
        if b.len() != self.m || !finite(b) {
            return None;
        }
        let mut rhs = vec![0.0_f64; self.m];
        for (dst, (&bv, &by)) in rhs.iter_mut().zip(b.iter().zip(&self.row_scales)) {
            *dst = bv / by;
        }
        for (r, &swap_i) in self.row_swaps.iter().enumerate().take(self.rank) {
            if swap_i != r {
                rhs.swap(r, swap_i);
            }
            let piv = *rhs.get(r)?;
            if piv == 0.0 {
                continue;
            }
            let f_col = self.f_cols.get(r * self.m..(r + 1) * self.m)?;
            for (dst, &f) in rhs.iter_mut().zip(f_col) {
                if f != 0.0 {
                    *dst -= f * piv;
                }
            }
        }
        for &rem in rhs.iter().skip(self.rank) {
            if !(rem.abs() <= tolerance) {
                return None;
            }
        }
        let mut origin = vec![0.0_f64; self.n];
        for (i, (&rv, &lead)) in rhs.iter().zip(&self.leads).enumerate().take(self.rank) {
            *origin.get_mut(*self.unknowns.get(i)?)? = rv / lead;
        }
        finite(&origin).then_some(origin)
    }
}

/// Every solution of `A x = b`, by elimination with complete pivoting on the rows scaled to
/// a largest entry of 1: `None` where the equations left without a pivot miss by more than
/// `tolerance` (in those rows' scale), where `A` has no columns, where `b` is not as long as
/// `A` has rows, where a value of `A`, `b` or the solutions is not finite, or where the
/// directions together are too large to store ([`crate::limits::MAX_ALLOC_BYTES`]).
#[must_use]
#[allow(clippy::neg_cmp_op_on_partial_ord)] // a NaN is refused
pub fn affine_solutions(a: &Matrix, b: &[f64], tolerance: f64) -> Option<AffineSolutions> {
    let factor = AffineFactor::factor(a)?;
    let origin = factor.solve(b, tolerance)?;
    Some(AffineSolutions {
        origin,
        directions: factor.directions,
    })
}

/// The `x` at which `|A x - b|` is least, by Householder QR: `None` for fewer rows than
/// columns, for a `b` not as long as `A` has rows, where a value of `A`, `b` or `x` is not
/// finite, and where `A`'s columns are dependent (a diagonal entry of the triangle at most
/// `tolerance` of the largest). The squares of the entries, and their products with `b`, must
/// stay in the range: past it the answer is `None` or wrong.
#[must_use]
pub fn least_squares(a: &Matrix, b: &[f64], tolerance: f64) -> Option<Vec<f64>> {
    let mut xs = least_squares_multi(a, &[b], tolerance)?;
    xs.pop()
}

/// Solves `min_x |A x - b_k|` for multiple right-hand sides `bs` sharing one matrix `A`
/// with a single Householder QR factorization. Returns `None` under the same conditions as
/// [`least_squares`].
#[must_use]
pub fn least_squares_multi(a: &Matrix, bs: &[&[f64]], tolerance: f64) -> Option<Vec<Vec<f64>>> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || !finite(a.as_slice()) || bs.iter().any(|b| b.len() != m || !finite(b)) {
        return None;
    }
    let k_rhs = bs.len();
    if k_rhs == 0 {
        return Some(Vec::new());
    }
    let mut columns = columns_of_multi(a, bs);
    let diagonal = reflect(&mut columns, m, n + k_rhs, n)?;
    let largest = diagonal.iter().fold(0.0_f64, |mx, d| mx.max(d.abs()));
    if !diagonal.iter().all(|d| d.abs() > tolerance * largest) {
        return None;
    }
    let mut out = Vec::with_capacity(k_rhs);
    for r_idx in 0..k_rhs {
        let mut x = columns.get((n + r_idx) * m..(n + r_idx) * m + n)?.to_vec();
        for k in (0..n).rev() {
            let (before, here) = x.split_at_mut(k);
            let value = here.first_mut()?;
            *value /= diagonal.get(k)?;
            let col = columns.get(k * m..k * m + k)?;
            for (bv, &r) in before.iter_mut().zip(col) {
                *bv -= r * *value;
            }
        }
        if !finite(&x) {
            return None;
        }
        out.push(x);
    }
    Some(out)
}

/// The upper triangle `R` of `A`'s QR factors, square: `|R x| = |A x|` for every `x`, so a
/// least squares over the rows of `A` is one over the rows of `R`. `None` for fewer rows than
/// columns, for no columns, and where a value of `A` or `R` is not finite. The products of the
/// entries must stay in the range: a column whose squares underflow counts as zero.
#[must_use]
pub fn triangular_factor(a: &Matrix) -> Option<Matrix> {
    let (m, n) = (a.num_rows(), a.num_columns());
    if m < n || n == 0 || !finite(a.as_slice()) {
        return None;
    }
    let mut columns = columns_of_multi(a, &[]);
    let diagonal = reflect(&mut columns, m, n, n)?;
    let mut out = vec![0.0; n * n];
    for (i, (row, d)) in out.chunks_mut(n).zip(diagonal).enumerate() {
        *row.get_mut(i)? = d;
        for (j_off, x) in row.get_mut(i + 1..)?.iter_mut().enumerate() {
            *x = *columns.get((i + 1 + j_off) * m + i)?;
        }
    }
    if !finite(&out) {
        return None;
    }
    Matrix::from_row_major(n, n, out).ok()
}

/// Packs `a` (row-major `m x n`) into a single contiguous column-major buffer of stride `m`
/// using 16x16 cache blocks, optionally appending right-hand-side columns `bs` (each length `m`).
fn columns_of_multi(a: &Matrix, bs: &[&[f64]]) -> Vec<f64> {
    const BLK: usize = 16;
    let (m, n) = (a.num_rows(), a.num_columns());
    let ncols = n + bs.len();
    let mut out = vec![0.0_f64; ncols * m];
    let src = a.as_slice();
    let mut i0 = 0;
    while i0 < m {
        let i_end = (i0 + BLK).min(m);
        let mut j0 = 0;
        while j0 < n {
            let j_end = (j0 + BLK).min(n);
            for i in i0..i_end {
                if let Some(row) = src.get(i * n + j0..i * n + j_end) {
                    for (j_off, &val) in row.iter().enumerate() {
                        if let Some(slot) = out.get_mut((j0 + j_off) * m + i) {
                            *slot = val;
                        }
                    }
                }
            }
            j0 += BLK;
        }
        i0 += BLK;
    }
    for (idx, rhs) in bs.iter().enumerate() {
        if let Some(dst) = out.get_mut((n + idx) * m..(n + idx + 1) * m) {
            dst.copy_from_slice(rhs);
        }
    }
    out
}

/// Householder's reflections that clear the first `count` columns below their diagonal,
/// applied to every column after each in 4-column blocks (reading the reflector from L1 once
/// per 4 columns while keeping each column's exact summation order): the triangle's diagonal,
/// its rows above the diagonal left in the columns.
fn reflect(columns: &mut [f64], m: usize, ncols: usize, count: usize) -> Option<Vec<f64>> {
    let mut diagonal = Vec::with_capacity(count);
    for k in 0..count {
        let split_at = (k + 1) * m;
        let (done, rest) = columns.split_at_mut_checked(split_at)?;
        let column = done.get_mut(k * m + k..split_at)?;
        let first_val = *column.first()?;
        let tail_sq = column.get(1..)?.iter().map(|&x| x * x).sum::<f64>();
        let size = (first_val * first_val + tail_sq).sqrt();
        if size == 0.0 {
            diagonal.push(0.0);
            continue;
        }
        // reflected onto the first axis, away from the column so that nothing cancels
        let to = if first_val > 0.0 { -size } else { size };
        let v0 = first_val - to;
        *column.first_mut()? = v0;
        let square = v0 * v0 + tail_sq;
        let inv_scale = 2.0 / square;
        let n_rest = ncols.saturating_sub(k + 1);
        let full_blocks = n_rest / 4;
        // Apply reflector 4 columns at a time (4x L1 reuse of `column`, 4x ILP).
        let (four_rest, rem_rest) = rest.split_at_mut_checked(full_blocks * 4 * m)?;
        for blk in four_rest.chunks_exact_mut(4 * m) {
            let (c01, c23) = blk.split_at_mut_checked(2 * m)?;
            let (c0, c1) = c01.split_at_mut_checked(m)?;
            let (c2, c3) = c23.split_at_mut_checked(m)?;
            let (o0, o1, o2, o3) = (
                c0.get_mut(k..m)?,
                c1.get_mut(k..m)?,
                c2.get_mut(k..m)?,
                c3.get_mut(k..m)?,
            );
            let (mut d0, mut d1, mut d2, mut d3) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
            for ((((&v, &x0), &x1), &x2), &x3) in column
                .iter()
                .zip(o0.iter())
                .zip(o1.iter())
                .zip(o2.iter())
                .zip(o3.iter())
            {
                d0 += v * x0;
                d1 += v * x1;
                d2 += v * x2;
                d3 += v * x3;
            }
            let (s0, s1, s2, s3) = (
                d0 * inv_scale,
                d1 * inv_scale,
                d2 * inv_scale,
                d3 * inv_scale,
            );
            if s0 != 0.0 || s1 != 0.0 || s2 != 0.0 || s3 != 0.0 {
                for ((((&v, x0), x1), x2), x3) in column
                    .iter()
                    .zip(o0.iter_mut())
                    .zip(o1.iter_mut())
                    .zip(o2.iter_mut())
                    .zip(o3.iter_mut())
                {
                    *x0 -= s0 * v;
                    *x1 -= s1 * v;
                    *x2 -= s2 * v;
                    *x3 -= s3 * v;
                }
            }
        }
        for other_col in rem_rest.chunks_exact_mut(m) {
            let other = other_col.get_mut(k..m)?;
            let dot = column
                .iter()
                .zip(&*other)
                .map(|(&v, &x)| v * x)
                .sum::<f64>();
            let s = dot * inv_scale;
            if s != 0.0 {
                for (x, &v) in other.iter_mut().zip(&*column) {
                    *x -= s * v;
                }
            }
        }
        diagonal.push(to);
    }
    Some(diagonal)
}

/// Whether a sum of squares is in `[2^-128, 2^128]`, far from where a square leaves the range:
/// its terms are finite, and those that underflow are too small to count. Not for 0 or a NaN.
pub(crate) fn in_plain_range(squares: f64) -> bool {
    const LEAST: f64 = f64::from_bits((1023 - 128) << 52);
    const MOST: f64 = f64::from_bits((1023 + 128) << 52);
    (LEAST..=MOST).contains(&squares)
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
        // two rows of rank 0: `n (n - 2)` values fit the limit, and the `n n` directions do not
        let n = 11_586;
        let zeros = matrix(2, n, &vec![0.0; 2 * n]);
        assert_eq!(affine_solutions(&zeros, &[0.0; 2], 1e-9), None);
    }

    /// A solution or a triangle past the range is refused.
    #[test]
    fn a_reduction_past_the_range_is_refused() {
        let small = matrix(1, 1, &[1e-150]);
        assert_eq!(least_squares(&small, &[1e200], 1e-12), None);
        for a in [&[1e200][..], &[1.0, f64::MAX, 1.0, f64::MAX]] {
            let n = a.len().isqrt();
            assert_eq!(triangular_factor(&matrix(n, n, a)), None, "{a:?}");
        }
    }
}
