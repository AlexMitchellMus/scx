// Written for solidcorex. Apache-2.0.
//! A second certified integral, for the tests: `[0, 1]` cut into cells, on each the
//! integrand's Taylor polynomial of degree `K - 2` about the cell's middle `c` (from a
//! [`Tay`] in `t`) plus Lagrange's remainder, whose coefficient is enclosed by the same
//! evaluation over the whole cell in [`Ivl`]. The polynomial integrates exactly, the
//! remainder to at most `|g_(K-1)| (|a - c|^K + |b - c|^K) / K`, and a cell whose
//! remainder is above its share of the tolerance is halved. It shares nothing with
//! [`super::area::certified`] but the integrand, and takes `w` as a series too, so the
//! tests check `I'` and the weight's series with it.

use scx_num::interval::Ivl;
use scx_num::ring::Ring;

use super::tay::{Tay, area_integrand};

/// The series' length in `t`: the cell's polynomial is of degree `K - 2`.
const K: usize = 12;
/// The cells `[0, 1]` starts as.
const START_CELLS: usize = 8;
/// The most cells one integral may take.
const MAX_CELLS: usize = 4096;

/// A scalar a cell's integral is taken in: a point ring (`f64` and series over it), whose
/// remainder is estimated, or an interval ring, whose remainder is enclosed.
pub(crate) trait CellScalar: Ring {
    /// Whether the ring encloses (the remainder is then evaluated over the cell).
    const ENCLOSES: bool;
    /// The constant `t` over the cell `[a, b]`: the interval, or for a point ring its
    /// middle `c`.
    fn over(a: f64, b: f64, c: f64) -> Self;
    /// The value `[-m, m]` with `m = |self| by`, coefficient by coefficient, rounded out
    /// (for a point ring, `m` itself, an estimate).
    fn spread(self, by: Ivl) -> Self;
    /// The largest magnitude of any coefficient.
    fn size(self) -> f64;
    /// The constant `x`: exactly in an interval ring, its middle in a point ring.
    fn lift_ivl(x: Ivl) -> Self;
}

impl CellScalar for f64 {
    const ENCLOSES: bool = false;
    fn over(_: f64, _: f64, c: f64) -> Self {
        c
    }
    fn spread(self, by: Ivl) -> Self {
        self.abs() * by.hi
    }
    fn size(self) -> f64 {
        self.abs()
    }
    fn lift_ivl(x: Ivl) -> Self {
        x.mid()
    }
}

impl CellScalar for Ivl {
    const ENCLOSES: bool = true;
    fn over(a: f64, b: f64, _: f64) -> Self {
        Ivl::new(a, b)
    }
    fn spread(self, by: Ivl) -> Self {
        let m = (Ivl::from(self.mag()) * by).hi;
        Ivl::new(-m, m)
    }
    fn size(self) -> f64 {
        self.mag()
    }
    fn lift_ivl(x: Ivl) -> Self {
        x
    }
}

impl<S: CellScalar, const N: usize> CellScalar for Tay<S, N> {
    const ENCLOSES: bool = S::ENCLOSES;
    fn over(a: f64, b: f64, c: f64) -> Self {
        Tay::constant(S::over(a, b, c))
    }
    fn spread(self, by: Ivl) -> Self {
        Self {
            c: self.c.map(|x| x.spread(by)),
        }
    }
    fn size(self) -> f64 {
        self.c.iter().fold(0.0, |m, x| m.max(x.size()))
    }
    fn lift_ivl(x: Ivl) -> Self {
        Tay::constant(S::lift_ivl(x))
    }
}

/// `x` is not finite.
fn bad(x: f64) -> bool {
    !x.is_finite()
}

/// The integral of the order-`n` integrand over `[0, 1]` at `w`, to an absolute tolerance
/// `tol` (enclosed when `S` encloses), and the cells it took; `None` past [`MAX_CELLS`]
/// or where a value is not finite.
pub(crate) fn integral<S: CellScalar>(n: usize, w: S, tol: f64) -> Option<(S, usize)> {
    let mut sum = S::lift(0.0);
    let mut cells = 0_usize;
    let mut todo: Vec<(f64, f64)> = (0..START_CELLS)
        .rev()
        .map(|i| {
            let k = START_CELLS as f64;
            (i as f64 / k, (i + 1) as f64 / k)
        })
        .collect();
    let wt = Tay::<S, K>::constant(w);
    while let Some((a, b)) = todo.pop() {
        cells += 1;
        if cells > MAX_CELLS {
            return None;
        }
        let c = 0.5 * (a + b);
        // the cell's extents left and right of c, enclosed
        let left = Ivl::from(c) - Ivl::from(a);
        let right = Ivl::from(b) - Ivl::from(c);
        let at_c = area_integrand(n, Tay::<S, K>::of_terms(S::lift(c), S::lift(1.0)), wt);
        let top = if S::ENCLOSES {
            area_integrand(n, Tay::<S, K>::of_terms(S::over(a, b, c), S::lift(1.0)), wt).at(K - 1)
        } else {
            at_c.at(K - 1)
        };
        // the remainder's integral: |g_(K-1)| (left^K + right^K) / K
        let kk = K as i32;
        let reach = (ipow(right, kk) + ipow(left, kk)) / Ivl::from(K as f64);
        let rest = top.spread(reach);
        if rest.size() > tol * (b - a) || bad(rest.size()) {
            if b - a < 1.0e-9 {
                return None;
            }
            todo.push((c, b));
            todo.push((a, c));
            continue;
        }
        // the polynomial's integral: g_k (right^(k+1) - (-left)^(k+1)) / (k + 1)
        let mut cell = rest;
        for k in 0..K - 1 {
            let e = (k + 1) as i32;
            let m = ipow(right, e) - ipow(Ivl::new(-left.hi, -left.lo), e);
            let m = m / Ivl::from(f64::from(e));
            cell = cell + at_c.at(k) * S::lift_ivl(m);
        }
        if bad(cell.size()) {
            return None;
        }
        sum = sum + cell;
    }
    Some((sum, cells))
}

/// `x^e` in intervals, by squaring (`e >= 1`).
fn ipow(x: Ivl, e: i32) -> Ivl {
    let mut r = Ivl::from(1.0);
    for _ in 0..e {
        r = r * x;
    }
    r
}
