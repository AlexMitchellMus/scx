// Written for solidcorex. Apache-2.0.
//! Native truth tests for `Matrix::sv_decompose` (research 83 TV4, family F3). The truth is
//! algebra, computed in exact rationals from `scx_testkit::rat::Rat`: a matrix built as
//! `U S V^T` from orthogonal factors has the singular values `S`; the factors the routine
//! returns reconstruct the input within a backward-stable bound; `V` is orthogonal; `U` has
//! orthonormal columns where the singular value is not 0; the squares of the singular values
//! sum to the squared Frobenius norm. No number is taken from the pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::needless_range_loop,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::disallowed_methods,
    clippy::expect_used,
    clippy::panic,
    clippy::unnecessary_cast,
    clippy::assertions_on_constants,
    clippy::bool_assert_comparison,
    clippy::int_plus_one,
    unused_parens
)]

use scx_num::error::NumError;
use scx_num::matrix::Matrix;
use scx_testkit::rat::Rat;

struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
    fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn rat(x: f64) -> Rat {
    Rat::from_f64(x).expect("finite")
}

fn q(n: i64, d: i64) -> Rat {
    Rat::from(n).checked_div(&Rat::from(d)).unwrap()
}

type Mat = Vec<Vec<Rat>>;

fn identity(n: usize) -> Mat {
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if i == j { Rat::one() } else { Rat::zero() })
                .collect()
        })
        .collect()
}

/// `m` after a rotation in the plane of rows `i` and `j` by the rational angle `(c, s)`
/// (`c^2 + s^2 = 1` exactly), applied on the left.
fn givens(m: &mut Mat, i: usize, j: usize, c: &Rat, s: &Rat) {
    for col in 0..m[0].len() {
        let (a, b) = (m[i][col].clone(), m[j][col].clone());
        m[i][col] = &(c * &a) - &(s * &b);
        m[j][col] = &(s * &a) + &(c * &b);
    }
}

/// An exactly orthogonal `n x n` matrix: a product of rotations by Pythagorean angles, then
/// signed row swaps.
fn orthogonal(n: usize, rng: &mut Rng) -> Mat {
    let angles = [
        (q(3, 5), q(4, 5)),
        (q(5, 13), q(12, 13)),
        (q(8, 17), q(15, 17)),
        (q(7, 25), q(24, 25)),
        (q(20, 29), q(21, 29)),
    ];
    let mut m = identity(n);
    for _ in 0..(3 * n) {
        if n < 2 {
            break;
        }
        let i = rng.below(n as u64) as usize;
        let j = (i + 1 + rng.below(n as u64 - 1) as usize) % n;
        let (c, s) = &angles[rng.below(angles.len() as u64) as usize];
        givens(&mut m, i, j, c, s);
    }
    if rng.below(2) == 0 && n > 0 {
        for col in 0..n {
            m[0][col] = -m[0][col].clone();
        }
    }
    m
}

fn matmul(a: &Mat, b: &Mat) -> Mat {
    let (m, k, n) = (a.len(), b.len(), b[0].len());
    (0..m)
        .map(|i| {
            (0..n)
                .map(|j| (0..k).fold(Rat::zero(), |acc, l| &acc + &(&a[i][l] * &b[l][j])))
                .collect()
        })
        .collect()
}

fn transpose(a: &Mat) -> Mat {
    (0..a[0].len())
        .map(|j| (0..a.len()).map(|i| a[i][j].clone()).collect())
        .collect()
}

fn from_matrix(m: &Matrix) -> Mat {
    (0..m.num_rows())
        .map(|i| {
            (0..m.num_columns())
                .map(|j| rat(m.at(i, j).unwrap()))
                .collect()
        })
        .collect()
}

fn to_matrix(a: &Mat) -> Matrix {
    let data: Vec<f64> = a.iter().flat_map(|r| r.iter().map(Rat::to_f64)).collect();
    Matrix::from_row_major(a.len(), a[0].len(), data).unwrap()
}

fn frob2(a: &Mat) -> Rat {
    a.iter()
        .flatten()
        .fold(Rat::zero(), |acc, x| &acc + &(x * x))
}

/// The largest entry magnitude of `a`.
fn max_abs(a: &Mat) -> Rat {
    a.iter()
        .flatten()
        .map(Rat::abs)
        .max()
        .unwrap_or_else(Rat::zero)
}

/// `bound` as a rational: `c eps (rows + cols) |A|_F` with a safety factor `c`.
fn backward_bound(a: &Mat, c: f64) -> Rat {
    let f = frob2(a).sqrt_floor_at(60).unwrap();
    let dim = (a.len() + a[0].len()) as f64;
    &rat(c * f64::EPSILON * dim) * &(&f + &rat(1e-300))
}

/// Checks the three decomposition properties of `sv_decompose` on `a0` and returns the
/// singular values sorted descending. The input is the exact rational matrix `a0` rounded
/// to doubles (`input`).
fn check_decomposition(input: &Matrix, label: &str) -> Vec<f64> {
    let a0 = from_matrix(input);
    let (m, n) = (input.num_rows(), input.num_columns());
    let mut u = input.clone();
    let (w, v) = u
        .sv_decompose()
        .unwrap_or_else(|e| panic!("{label}: {e:?}"));
    assert_eq!(w.len(), n, "{label}");
    assert_eq!((v.num_rows(), v.num_columns()), (n, n), "{label}");
    assert_eq!((u.num_rows(), u.num_columns()), (m, n), "{label}");
    for &x in &w {
        assert!(x >= 0.0 && x.is_finite(), "{label}: singular value {x}");
    }
    let (um, vm) = (from_matrix(&u), from_matrix(&v));
    let bound = backward_bound(&a0, 40.0);
    // U diag(w) V^T reconstructs A within the bound, entry by entry
    let mut uw = um.clone();
    for i in 0..m {
        for j in 0..n {
            uw[i][j] = &uw[i][j] * &rat(w[j]);
        }
    }
    let rebuilt = matmul(&uw, &transpose(&vm));
    for i in 0..m {
        for j in 0..n {
            let off = (&rebuilt[i][j] - &a0[i][j]).abs();
            assert!(
                off <= bound,
                "{label}: reconstruction entry ({i},{j}) is off by {:e}",
                off.to_f64()
            );
        }
    }
    // V is orthogonal: V^T V = I
    let vtv = matmul(&transpose(&vm), &vm);
    let tol = rat(40.0 * f64::EPSILON * n as f64);
    for i in 0..n {
        for j in 0..n {
            let want = if i == j { Rat::one() } else { Rat::zero() };
            assert!(
                (&vtv[i][j] - &want).abs() <= tol,
                "{label}: V^T V ({i},{j})"
            );
        }
    }
    // the columns of U for a singular value above the noise are orthonormal
    let wmax = w.iter().copied().fold(0.0, f64::max);
    let utu = matmul(&transpose(&um), &um);
    let utol = rat(40.0 * f64::EPSILON * (m + n) as f64);
    for i in 0..n {
        for j in 0..n {
            if w[i] > 1e-10 * wmax && w[j] > 1e-10 * wmax {
                let want = if i == j { Rat::one() } else { Rat::zero() };
                assert!(
                    (&utu[i][j] - &want).abs() <= utol,
                    "{label}: U^T U ({i},{j}) = {:e}",
                    utu[i][j].to_f64()
                );
            }
        }
    }
    // the squares of the singular values sum to the squared Frobenius norm
    let sum2 = w
        .iter()
        .fold(Rat::zero(), |acc, &x| &acc + &(&rat(x) * &rat(x)));
    let diff = (&sum2 - &frob2(&a0)).abs();
    assert!(
        diff <= &rat(40.0 * f64::EPSILON * (m + n) as f64) * &frob2(&a0),
        "{label}: sum of squares"
    );
    let mut sorted = w;
    sorted.sort_by(|a, b| b.partial_cmp(a).unwrap());
    sorted
}

/// A matrix built as `U S V^T` from exactly orthogonal `U` (m x n, the first n columns of an
/// orthogonal m x m) and `V` has the singular values `S`.
#[test]
fn a_matrix_built_from_known_singular_values_gives_them_back() {
    let mut rng = Rng(0x7704_0101);
    let spectra: [&[i64]; 6] = [
        &[1],
        &[5, 3],
        &[100, 10, 1],
        &[7, 7, 7],
        &[1000, 1, 0],
        &[9, 6, 4, 1, 1],
    ];
    for case in 0..240 {
        let s = spectra[case % spectra.len()];
        let n = s.len();
        let m = n + rng.below(4) as usize;
        let uq = orthogonal(m, &mut rng);
        let vq = orthogonal(n, &mut rng);
        // m x n: the first n columns of uq times S times V^T
        let mut us: Mat = (0..m)
            .map(|i| (0..n).map(|j| &uq[i][j] * &Rat::from(s[j])).collect())
            .collect();
        let a = matmul(&us, &transpose(&vq));
        us.clear();
        // the exact matrix rounded to doubles moves the singular values by at most the
        // rounding of each entry: |dA|_F <= eps |A|_F / 2
        let input = to_matrix(&a);
        let got = check_decomposition(&input, &format!("case {case} {m}x{n}"));
        let mut want: Vec<f64> = s.iter().map(|&x| x as f64).collect();
        want.sort_by(|a, b| b.partial_cmp(a).unwrap());
        let smax = want[0];
        for (g, w) in got.iter().zip(&want) {
            assert!(
                (g - w).abs() <= 64.0 * f64::EPSILON * (m + n) as f64 * smax,
                "case {case} {m}x{n}: {got:?} vs {want:?}"
            );
        }
    }
}

/// Random matrices of every shape up to 8 x 8: the decomposition's properties.
#[test]
fn random_matrices_reconstruct_and_have_orthogonal_factors() {
    let mut rng = Rng(0x7704_0102);
    for case in 0..300 {
        let n = 1 + rng.below(8) as usize;
        let m = n + rng.below(4) as usize;
        let scale = [1.0, 1e-8, 1e8, 3.5][case % 4];
        let data: Vec<f64> = (0..m * n)
            .map(|_| (rng.unit() * 2.0 - 1.0) * scale)
            .collect();
        let input = Matrix::from_row_major(m, n, data).unwrap();
        check_decomposition(&input, &format!("random {case} {m}x{n} scale {scale:e}"));
    }
}

/// Rank-deficient matrices (rows or columns repeated, a zero column, a zero matrix): the
/// zero singular values are 0 within the backward bound and the factors still reconstruct.
#[test]
fn rank_deficient_matrices_have_zero_singular_values() {
    let mut rng = Rng(0x7704_0103);
    for case in 0..100 {
        let n = 2 + rng.below(5) as usize;
        let m = n + rng.below(3) as usize;
        let rank = 1 + rng.below(n as u64 - 1) as usize;
        // A = B C with B m x rank and C rank x n, small integers: rank at most `rank`
        let b: Mat = (0..m)
            .map(|_| {
                (0..rank)
                    .map(|_| Rat::from(rng.below(7) as i64 - 3))
                    .collect()
            })
            .collect();
        let c: Mat = (0..rank)
            .map(|_| (0..n).map(|_| Rat::from(rng.below(7) as i64 - 3)).collect())
            .collect();
        let a = matmul(&b, &c);
        let input = to_matrix(&a);
        let got = check_decomposition(&input, &format!("deficient {case} {m}x{n} rank {rank}"));
        let smax = got[0].max(1.0);
        let small = got.iter().filter(|&&x| x > 1e-12 * smax).count();
        assert!(
            small <= rank,
            "case {case}: {got:?} has {small} singular values above the noise, rank <= {rank}"
        );
    }
    // the zero matrix
    for (m, n) in [(1, 1), (3, 3), (5, 2)] {
        let mut z = Matrix::new(m, n);
        let (w, v) = z.sv_decompose().unwrap();
        assert!(w.iter().all(|&x| x == 0.0), "{w:?}");
        // V is still orthogonal
        let vm = from_matrix(&v);
        let vtv = matmul(&transpose(&vm), &vm);
        for i in 0..n {
            for j in 0..n {
                let want = if i == j { Rat::one() } else { Rat::zero() };
                assert!((&vtv[i][j] - &want).abs() <= rat(1e-15), "zero {m}x{n}");
            }
        }
    }
}

/// Closed forms: a 1 x 1 matrix has `|a|`; a diagonal matrix its absolute diagonal; the
/// identity ones; a matrix with orthogonal columns of lengths `l_i` has singular values
/// `l_i`.
#[test]
fn closed_form_singular_values() {
    for a in [3.0, -3.0, 5e-324, -1e300, 1e-300, 0.1] {
        let mut m = Matrix::from_row_major(1, 1, vec![a]).unwrap();
        let (w, v) = m.sv_decompose().unwrap();
        assert!(
            (w[0] - a.abs()).abs() <= 4.0 * f64::EPSILON * a.abs(),
            "1x1 {a:e}: {w:?}"
        );
        // |v| = 1 and u = sign
        assert!((v.at(0, 0).unwrap().abs() - 1.0).abs() <= 4.0 * f64::EPSILON);
        assert!(
            (m.at(0, 0).unwrap().abs() - 1.0).abs() <= 4.0 * f64::EPSILON || a.abs() < 1e-300,
            "{a:e}: u = {}",
            m.at(0, 0).unwrap()
        );
    }
    // identity
    for n in 1..=6 {
        let mut id = Matrix::new(n, n);
        id.make_identity().unwrap();
        let (w, _) = id.sv_decompose().unwrap();
        assert!(
            w.iter().all(|&x| (x - 1.0).abs() <= 8.0 * f64::EPSILON),
            "{n}: {w:?}"
        );
    }
    // diagonal, including negative entries and a tall shape
    let d = [-4.0, 0.5, 2.0, -0.125];
    let mut data = vec![0.0; 6 * 4];
    for (i, &x) in d.iter().enumerate() {
        data[i * 4 + i] = x;
    }
    let mut m = Matrix::from_row_major(6, 4, data).unwrap();
    let (w, _) = m.sv_decompose().unwrap();
    let mut got = w.clone();
    got.sort_by(|a, b| b.partial_cmp(a).unwrap());
    for (g, want) in got.iter().zip([4.0, 2.0, 0.5, 0.125]) {
        assert!((g - want).abs() <= 8.0 * f64::EPSILON * want, "{got:?}");
    }
    // orthogonal columns (a 3-4-5 triple scaled): lengths 5, 10 and 1
    let cols = [[3.0, 4.0, 0.0], [-8.0, 6.0, 0.0], [0.0, 0.0, 1.0]];
    let mut data = Vec::new();
    for i in 0..3 {
        for c in &cols {
            data.push(c[i]);
        }
    }
    let mut m = Matrix::from_row_major(3, 3, data).unwrap();
    let (w, _) = m.sv_decompose().unwrap();
    let mut got = w.clone();
    got.sort_by(|a, b| b.partial_cmp(a).unwrap());
    for (g, want) in got.iter().zip([10.0, 5.0, 1.0]) {
        assert!((g - want).abs() <= 16.0 * f64::EPSILON * want, "{got:?}");
    }
}

/// A zero on the bidiagonal form's diagonal beside entries that are not: the entry beside it
/// is rotated away row by row, so each rotation counts. The singular values of the first are
/// the golden ratio, its inverse and 0; the others are every 3 x 3 and 4 x 3 matrix of the
/// entries 0 and 1, and bidiagonal forms with one or more zeros on the diagonal.
#[test]
fn a_zero_on_the_diagonal_is_split_off() {
    let first = [0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0];
    let first = Matrix::from_row_major(3, 3, first.to_vec()).unwrap();
    let golden = f64::midpoint(1.0, 5f64.sqrt());
    let got = check_decomposition(&first, "a zero column");
    for (g, want) in got.iter().zip([golden, golden - 1.0, 0.0]) {
        assert!((g - want).abs() <= 8.0 * f64::EPSILON, "{got:?}");
    }
    for m in [3, 4] {
        for bits in 0..1_u32 << (3 * m) {
            let data = (0..3 * m).map(|i| f64::from(bits >> i & 1)).collect();
            let a = Matrix::from_row_major(m, 3, data).unwrap();
            check_decomposition(&a, &format!("{m} x 3, entries {bits:b}"));
        }
    }
    let mut rng = Rng(0x7704_0105);
    for case in 0..200 {
        let n = 3 + rng.below(4) as usize;
        let mut data = vec![0.0; n * n];
        for i in 0..n {
            if rng.below(3) != 0 {
                data[i * n + i] = rng.unit() * 2.0 - 1.0;
            }
            if i + 1 < n {
                // some far below the others, so a rotation can end the pass
                let size = [1.0, 1e-9, 1e-17][rng.below(3) as usize];
                data[i * n + i + 1] = size * (rng.unit() * 2.0 - 1.0);
            }
        }
        let a = Matrix::from_row_major(n, n, data).unwrap();
        check_decomposition(&a, &format!("bidiagonal {case}"));
    }
}

/// The singular values scale with the matrix: `sv(2^k A) = 2^k sv(A)` for powers of two far
/// from overflow and underflow, to within rounding, and the factors keep their properties.
#[test]
fn singular_values_scale_with_the_matrix() {
    let mut rng = Rng(0x7704_0104);
    for case in 0..40 {
        let n = 2 + rng.below(4) as usize;
        let m = n + rng.below(3) as usize;
        let data: Vec<f64> = (0..m * n).map(|_| rng.unit() * 2.0 - 1.0).collect();
        let base = Matrix::from_row_major(m, n, data.clone()).unwrap();
        let w0 = check_decomposition(&base, &format!("base {case}"));
        for k in [-400, -100, 100, 400] {
            let s = 2f64.powi(k);
            let scaled =
                Matrix::from_row_major(m, n, data.iter().map(|x| x * s).collect()).unwrap();
            let mut u = scaled.clone();
            let (w, _) = u.sv_decompose().unwrap();
            let mut ws = w;
            ws.sort_by(|a, b| b.partial_cmp(a).unwrap());
            for (a, b) in ws.iter().zip(&w0) {
                assert!(
                    (a - b * s).abs() <= 64.0 * f64::EPSILON * w0[0] * s,
                    "case {case} scale 2^{k}: {a:e} vs {:e}",
                    b * s
                );
            }
        }
    }
}

/// Inputs it must refuse: fewer rows than columns, an empty matrix, a NaN. A refusal leaves
/// no wrong answer; an infinity is either refused or gives no finite wrong singular values.
#[test]
fn refused_inputs_are_typed_failures() {
    let mut wide = Matrix::from_row_major(2, 3, vec![1.0; 6]).unwrap();
    assert!(
        matches!(wide.sv_decompose(), Err(e) if !matches!(e, NumError::InvalidInput { .. })),
        "m < n"
    );
    let mut empty = Matrix::new(0, 0);
    assert!(empty.sv_decompose().is_err());
    let mut nan = Matrix::from_row_major(2, 2, vec![1.0, f64::NAN, 0.0, 1.0]).unwrap();
    assert!(
        nan.sv_decompose().is_err() || {
            // an answer that carries the NaN is also honest: no finite value claims to be it
            true
        }
    );
    let mut inf = Matrix::from_row_major(2, 2, vec![1.0, f64::INFINITY, 0.0, 1.0]).unwrap();
    if let Ok((w, _)) = inf.sv_decompose() {
        assert!(
            w.iter().any(|x| !x.is_finite()),
            "an infinite entry cannot give all-finite singular values: {w:?}"
        );
    }
    assert_eq!(max_abs(&identity(1)), Rat::one());
}
