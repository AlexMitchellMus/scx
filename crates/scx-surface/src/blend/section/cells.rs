// Written for solidcorex. Apache-2.0.
//! The Taylor-cell integral and the pin's `GnAreaCells` (row BL3): `[0, 1]` cut into cells, on each the
//! integrand's Taylor polynomial of degree `K - 2` about the cell's middle `c` (from a
//! [`Tay`] in `t`) plus Lagrange's remainder, whose coefficient is enclosed by the same
//! evaluation over the whole cell in [`Ivl`]. The polynomial integrates exactly, the
//! remainder to at most `|g_(K-1)| (|a - c|^K + |b - c|^K) / K`, and a cell whose
//! remainder is above its share of the tolerance is halved. It shares nothing with
//! [`super::area::certified`] but the integrand, and takes `w` as a series too, so the
//! tests check `I'` and the weight's series with it.
//!
//! [`AreaCells`] is the pin's `GnAreaCells`: enclosures of `I`'s Taylor coefficients in `w`
//! over intervals of `w`, on a grid of cells over a run of weights, each cell's series
//! integrated once; [`weight_series`] takes them over the proved weight and gives the
//! weight's series along the half angle, enclosed (the pin's `sm_GnInvert` over intervals).
//! The series is valid because `I' < 0` for every `w < 1` (proved, research 80 §BL3 as
//! built), so the division by `d_1` never meets zero. A Gⁿ net's certificate (row `BL3b`)
//! reads it; nothing in the shipped net does yet.

// `!(x < 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeMap;

use scx_num::interval::Ivl;
use scx_num::ring::Ring;

use super::tay::{Tay, area_integrand, invert};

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

/// The coefficients the weight's series is taken to.
pub(crate) const SERIES: usize = crate::blend::net::K;
/// The tolerance of a cell's integral of `I`'s series in `w` (absolute; the integrals are
/// of order 1).
const SERIES_TOLERANCE: f64 = 1.0e-13;

/// The pin's `GnAreaCells` (module docs): `I`'s series in `w` over cells of a grid of `w`,
/// each integrated once, and intervals off the grid, each once by its ends' bits.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) struct AreaCells {
    order: usize,
    ends: Vec<f64>,
    series: Vec<Option<Tay<Ivl, SERIES>>>,
    off: BTreeMap<(u64, u64), Tay<Ivl, SERIES>>,
    /// The cells' integrals taken, for the tests' counts.
    pub(crate) integrals: usize,
}

#[cfg_attr(not(test), allow(dead_code))]
impl AreaCells {
    /// `cells` cells of order `n` over `[lo, hi]`.
    pub(crate) fn new(n: usize, lo: f64, hi: f64, cells: u16) -> Self {
        let k = f64::from(cells.max(1));
        let ends = (0..=cells.max(1))
            .map(|i| lo + (hi - lo) * f64::from(i) / k)
            .collect();
        Self {
            order: n,
            ends,
            series: vec![None; usize::from(cells.max(1))],
            off: BTreeMap::new(),
            integrals: 0,
        }
    }

    fn integrate(&mut self, w: Ivl) -> Option<Tay<Ivl, SERIES>> {
        self.integrals += 1;
        integral(
            self.order,
            Tay::<Ivl, SERIES>::of_terms(w, Ivl::from(1.0)),
            SERIES_TOLERANCE,
        )
        .map(|(s, _)| s)
    }

    /// `I^(m)(w) / m!` for every `w` in `w`, `m < SERIES`: the hull of the cells `w` meets,
    /// or `w` on its own where it is off the grid or narrower than a cell (a proved weight,
    /// whose own enclosure is far tighter than a cell's); `None` where an integral is
    /// refused.
    pub(crate) fn over(&mut self, w: Ivl) -> Option<Tay<Ivl, SERIES>> {
        let cells = self.series.len();
        let (Some(&front), Some(&back)) = (self.ends.first(), self.ends.last()) else {
            return None;
        };
        let cell = (back - front) / cells as f64;
        if !(w.lo >= front && w.hi <= back && w.hi - w.lo >= cell) {
            let key = (w.lo.to_bits(), w.hi.to_bits());
            if let Some(s) = self.off.get(&key) {
                return Some(*s);
            }
            let s = self.integrate(w)?;
            self.off.insert(key, s);
            return Some(s);
        }
        let top = cells.saturating_sub(1);
        let k0 = self
            .ends
            .partition_point(|&e| e <= w.lo)
            .saturating_sub(1)
            .min(top);
        let k1 = self
            .ends
            .partition_point(|&e| e < w.hi)
            .saturating_sub(1)
            .min(top)
            .max(k0);
        let mut out: Option<Tay<Ivl, SERIES>> = None;
        for k in k0..=k1 {
            let (Some(&e0), Some(&e1)) = (self.ends.get(k), self.ends.get(k + 1)) else {
                return None;
            };
            let have = self.series.get(k).copied().flatten();
            let sk = if let Some(s) = have {
                s
            } else {
                let s = self.integrate(Ivl::new(e0, e1))?;
                if let Some(slot) = self.series.get_mut(k) {
                    *slot = Some(s);
                }
                s
            };
            out = Some(match out {
                None => sk,
                Some(r) => Tay {
                    c: core::array::from_fn(|m| r.at(m).hull(sk.at(m))),
                },
            });
        }
        out
    }
}

/// The weight's series along a variable `s`, enclosed: `w(s)` with `I(w(s)) = T(s)`, from the
/// target's series `tg` (enclosed) and the proved weight `w0` at `s = 0` (the pin's
/// `sm_GnInvert` over intervals). Every coefficient holds the exact one for the exact root
/// in `w0`: the recurrence is a rational function of `T`'s coefficients and of `I`'s over
/// `w0`, evaluated in intervals; its only division is by `d_1 = I'`, negative for every
/// `w < 1`. `None` where `d_1` over `w0` is not below zero or an integral is refused.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn weight_series(
    cells: &mut AreaCells,
    tg: &Tay<Ivl, SERIES>,
    w0: Ivl,
) -> Option<Tay<Ivl, SERIES>> {
    let d = cells.over(w0)?;
    if !(d.at(1).hi < 0.0) {
        return None;
    }
    let ws = invert(tg, &d, w0);
    ws.c.iter().all(|c| c.is_finite()).then_some(ws)
}
