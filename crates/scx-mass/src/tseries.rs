// Written for solidcorex. Apache-2.0.
//! [`Ser`]: a truncated Taylor series in two variables `(dt, ds)` over [`Ivl`], the ring the
//! volume enclosure evaluates a surface patch in (research 72 §14.16).
//!
//! - **Degree.** A series holds the coefficients of `dt^i ds^j` for `i + j <= n`, `n` at
//!   most [`MAX`]; a sum or product keeps the lower degree of its operands, a lifted
//!   constant has degree [`MAX`] (it is exact at every degree).
//! - **Two readings.** Seeded at a point (the constant term a point interval), the
//!   coefficients enclose the Taylor coefficients there. Seeded over a box (the constant
//!   term the box's interval), they enclose the Taylor coefficients at every point of the
//!   box: the Lagrange remainder's coefficients.
//! - **Capacity.** A series holds up to `L` coefficients, the degree [`Ser::TOP`] the
//!   most `L` holds; [`LEN`] holds degree [`MAX`] and [`SMALL`] serves degree [`SMALL_TOP`]
//!   (it holds one more: a lifted constant has the capacity's top degree, and its derivative
//!   one less). A cell evaluates in the least capacity its degree fits, so an operation copies and zeroes
//!   what that degree needs and not the whole [`MAX`] table. A capacity's coefficients are
//!   the first `L` of the full table's, bit for bit (each coefficient is a function of the
//!   ones of no higher degree), so the capacity never changes a result read at or below
//!   the degree.
//! - **Exact zeros.** A coefficient that is exactly zero stays zero: interval rounding would
//!   otherwise widen it to a few subnormals and every product after it.

use core::ops::{Add, Div, Mul, Sub};

use scx_num::interval::Ivl;
use scx_num::ring::Ring;

/// The highest degree a series holds.
pub(crate) const MAX: usize = 9;
/// The coefficients of a series of degree [`MAX`].
pub(crate) const LEN: usize = len(MAX);
/// The degree the small capacity serves: a cell at its first order and the remainder one
/// above it, and a strip.
pub(crate) const SMALL_TOP: usize = 4;
/// The small capacity: degree [`SMALL_TOP`] and one more, so a lifted constant's
/// derivative (one degree below the capacity's top) still reaches every served degree.
pub(crate) const SMALL: usize = len(SMALL_TOP + 1);

/// The coefficients of a series of degree `n`.
pub(crate) const fn len(n: usize) -> usize {
    (n + 1) * (n + 2) / 2
}

/// The index of `dt^i ds^j`: total degree first, then the power of `ds`.
pub(crate) const fn index(i: usize, j: usize) -> usize {
    let d = i + j;
    d * (d + 1) / 2 + j
}

/// The powers `(i, j)` of each index below `len(n)`, in index order.
fn powers(n: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..=n).flat_map(|d| (0..=d).map(move |j| (d - j, j)))
}

const ZERO: Ivl = Ivl::new(0.0, 0.0);

fn is_zero(x: Ivl) -> bool {
    x.lo == 0.0 && x.hi == 0.0
}

fn neg(x: Ivl) -> Ivl {
    Ivl::new(-x.hi, -x.lo)
}

/// `a + b`, exact when either is exactly zero.
#[inline]
fn plus(a: Ivl, b: Ivl) -> Ivl {
    if is_zero(a) {
        b
    } else if is_zero(b) {
        a
    } else {
        a + b
    }
}

/// `a * b`, exactly zero when either is.
fn times(a: Ivl, b: Ivl) -> Ivl {
    if is_zero(a) || is_zero(b) {
        ZERO
    } else {
        a * b
    }
}

/// The indices of the nonzero coefficients among the first `upto` of `c`, in index order,
/// and how many there are (a capacity's indices fit a byte: [`LEN`] is 55).
fn nonzero<const L: usize>(c: &[Ivl; L], upto: usize) -> ([u8; L], usize) {
    let mut live = [0_u8; L];
    let mut count = 0;
    for (k, &x) in c.iter().enumerate().take(upto) {
        if !is_zero(x)
            && let Some(slot) = live.get_mut(count)
        {
            *slot = k as u8;
            count += 1;
        }
    }
    (live, count)
}

/// A truncated series in `(dt, ds)` over [`Ivl`], holding up to `L` coefficients (module
/// docs). The coefficients past the degree's are never read.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Ser<const L: usize = LEN> {
    n: usize,
    c: [Ivl; L],
}

/// The highest degree `l` coefficients hold.
const fn top(l: usize) -> usize {
    let mut n = 0;
    while len(n + 1) <= l {
        n += 1;
    }
    n
}

/// The degree and the `ds` power of each of the first `L` indices, in index order.
#[allow(
    clippy::indexing_slicing,
    reason = "a const fn cannot call get_mut; k < L is checked, and a miss fails the build"
)]
const fn terms<const L: usize>() -> [(usize, usize); L] {
    let mut t = [(0, 0); L];
    let mut k = 0;
    let mut d = 0;
    while k < L {
        let mut j = 0;
        while j <= d && k < L {
            t[k] = (d, j);
            k += 1;
            j += 1;
        }
        d += 1;
    }
    t
}

impl<const L: usize> Ser<L> {
    /// The highest degree the capacity holds.
    pub(crate) const TOP: usize = top(L);
    /// The degree and `ds` power of each index (`powers(TOP)`).
    const TERMS: [(usize, usize); L] = terms::<L>();

    /// The constant `x` at degree `n` (at most [`Self::TOP`]).
    pub(crate) fn constant(x: Ivl, n: usize) -> Self {
        let mut c = [ZERO; L];
        if let Some(c0) = c.first_mut() {
            *c0 = x;
        }
        Self {
            n: n.min(Self::TOP),
            c,
        }
    }

    /// `x + dt` at degree `n`.
    pub(crate) fn var_t(x: Ivl, n: usize) -> Self {
        let mut s = Self::constant(x, n);
        if s.n >= 1 {
            s.set(1, 0, Ivl::from(1.0));
        }
        s
    }

    /// `x + ds` at degree `n`.
    pub(crate) fn var_s(x: Ivl, n: usize) -> Self {
        let mut s = Self::constant(x, n);
        if s.n >= 1 {
            s.set(0, 1, Ivl::from(1.0));
        }
        s
    }

    /// `Σ_k coeffs[k] dt^k` at degree `n`.
    pub(crate) fn in_t(coeffs: &[Ivl], n: usize) -> Self {
        let mut s = Self::constant(ZERO, n);
        for (k, &x) in coeffs.iter().enumerate().take(s.n + 1) {
            s.set(k, 0, x);
        }
        s
    }

    /// Sets the coefficient of `dt^i ds^j`, at or below the degree.
    fn set(&mut self, i: usize, j: usize, x: Ivl) {
        if i + j <= self.n
            && let Some(c) = self.c.get_mut(index(i, j))
        {
            *c = x;
        }
    }

    /// The degree.
    #[cfg(test)]
    pub(crate) const fn degree(&self) -> usize {
        self.n
    }

    /// The coefficient of `dt^i ds^j`; zero past the degree.
    pub(crate) fn at(&self, i: usize, j: usize) -> Ivl {
        if i + j > self.n {
            return ZERO;
        }
        self.c.get(index(i, j)).copied().unwrap_or(ZERO)
    }

    /// The coefficients up to the degree.
    fn live(&self) -> &[Ivl] {
        self.c.get(..len(self.n)).unwrap_or(&self.c)
    }

    /// Each coefficient times `x` (the product by a constant, without a series product).
    pub(crate) fn scale(&self, x: Ivl) -> Self {
        let mut out = Self::constant(ZERO, self.n);
        for (o, &c) in out.c.iter_mut().zip(self.live()) {
            *o = times(c, x);
        }
        out
    }

    /// The constant term met with `[lo, hi]`, a second enclosure of the same value; left as
    /// it is where the two miss (only rounding past both could cause that).
    pub(crate) fn clip_constant(mut self, lo: f64, hi: f64) -> Self {
        if let Some(c) = self.c.first_mut() {
            let (a, b) = (c.lo.max(lo), c.hi.min(hi));
            if a <= b {
                *c = Ivl::new(a, b);
            }
        }
        self
    }

    /// `d/dt`, one degree lower (degree 0 stays 0: nothing is known of its derivative, and
    /// no caller asks).
    pub(crate) fn deriv_t(&self) -> Self {
        let n = self.n.saturating_sub(1);
        let mut out = Self::constant(ZERO, n);
        for (i, j) in powers(n) {
            let x = self.at(i + 1, j);
            if !is_zero(x) {
                out.set(i, j, x * Ivl::from((i + 1) as f64));
            }
        }
        out
    }

    /// `d/ds`, one degree lower.
    pub(crate) fn deriv_s(&self) -> Self {
        let n = self.n.saturating_sub(1);
        let mut out = Self::constant(ZERO, n);
        for (i, j) in powers(n) {
            let x = self.at(i, j + 1);
            if !is_zero(x) {
                out.set(i, j, x * Ivl::from((j + 1) as f64));
            }
        }
        out
    }

    /// `self + b` at the lower degree.
    fn sum(&self, b: &Self) -> Self {
        let mut out = Self::constant(ZERO, self.n.min(b.n));
        for ((o, &x), &y) in out.c.iter_mut().zip(&self.c).zip(&b.c).take(len(out.n)) {
            *o = plus(x, y);
        }
        out
    }

    /// `self - b` at the lower degree.
    fn difference(&self, b: &Self) -> Self {
        let mut out = Self::constant(ZERO, self.n.min(b.n));
        for ((o, &x), &y) in out.c.iter_mut().zip(&self.c).zip(&b.c).take(len(out.n)) {
            *o = if is_zero(y) {
                x
            } else if is_zero(x) {
                neg(y)
            } else {
                x - y
            };
        }
        out
    }

    /// `self b` at the lower degree. Each coefficient sums its products in the order of
    /// `self`'s terms, then `b`'s (index order both), skipping zero terms; the loops walk
    /// the arrays by index.
    ///
    /// `b`'s nonzero terms are listed once, in index order, and each of `self`'s nonzero
    /// terms walks that list: the products and their order into each coefficient
    /// are those of the walk over every term, which skipped the same zeros one by one, so
    /// every bit is the same. A patch's series are sparse (a trim's `u(t)` has no `ds`
    /// term, a lifted constant one term), so the walk over every term was mostly zero tests.
    fn product(&self, b: &Self) -> Self {
        let n = self.n.min(b.n);
        let mut out = Self::constant(ZERO, n);
        let (live, count) = nonzero::<L>(&b.c, len(n));
        let live = live.get(..count).unwrap_or(&[]);
        for (&x, &(da, aj)) in self.c.iter().zip(&Self::TERMS).take(len(n)) {
            if is_zero(x) {
                continue;
            }
            // `b`'s terms of degree at most `n - da`: a prefix of the index order
            let reach = len(n - da);
            for &kb in live {
                let kb = usize::from(kb);
                if kb >= reach {
                    break;
                }
                let (Some(&y), Some(&(db, bj))) = (b.c.get(kb), Self::TERMS.get(kb)) else {
                    continue;
                };
                let d = da + db;
                if let Some(o) = out.c.get_mut(d * (d + 1) / 2 + aj + bj) {
                    *o = plus(*o, x * y);
                }
            }
        }
        out
    }

    /// The coefficients of `self b` at its degree alone (the lower ones zero): each is the
    /// one [`Self::product`] gives, bit for bit, since it sums the same products in the same
    /// order. A cell's remainder reads only those.
    pub(crate) fn product_top(&self, b: &Self) -> Self {
        let n = self.n.min(b.n);
        let mut out = Self::constant(ZERO, n);
        let (live, count) = nonzero::<L>(&b.c, len(n));
        let live = live.get(..count).unwrap_or(&[]);
        for (&x, &(da, aj)) in self.c.iter().zip(&Self::TERMS).take(len(n)) {
            if is_zero(x) {
                continue;
            }
            // `b`'s terms of degree `n - da` exactly: indices from `len(n - da - 1)`
            let (from, reach) = (if da < n { len(n - da - 1) } else { 0 }, len(n - da));
            for &kb in live {
                let kb = usize::from(kb);
                if kb >= reach {
                    break;
                }
                if kb < from {
                    continue;
                }
                let (Some(&y), Some(&(_, bj))) = (b.c.get(kb), Self::TERMS.get(kb)) else {
                    continue;
                };
                if let Some(o) = out.c.get_mut(n * (n + 1) / 2 + aj + bj) {
                    *o = plus(*o, x * y);
                }
            }
        }
        out
    }

    /// `1 / self`: `r0 = 1 / b0`, `r_a = -r0 Σ_{0 < g <= a} b_g r_{a - g}`.
    ///
    /// `self`'s nonzero terms past the constant are listed once in the sum's order (`gi`,
    /// then `gj`), and each coefficient walks that list; a zero term of `self` or
    /// of `r` adds nothing, so skipping one keeps every bit.
    fn recip(&self) -> Self {
        let n = self.n;
        let b0 = self.c.first().copied().unwrap_or(ZERO);
        let mut r = Self::constant(Ivl::from(1.0) / b0, n);
        let r0 = r.c.first().copied().unwrap_or(ZERO);
        // (gi, gj) of every nonzero term, gi then gj ascending: the sum's own order
        let mut terms = [(0_u8, 0_u8); L];
        let mut count = 0;
        for gi in 0..=n {
            for gj in 0..=n - gi {
                if gi + gj == 0 {
                    continue;
                }
                if self.c.get(index(gi, gj)).is_some_and(|&x| !is_zero(x))
                    && let Some(t) = terms.get_mut(count)
                {
                    *t = (gi as u8, gj as u8);
                    count += 1;
                }
            }
        }
        let terms = terms.get(..count).unwrap_or(&[]);
        for (k, &(d, j)) in Self::TERMS.iter().enumerate().take(len(n)).skip(1) {
            let i = d - j;
            let mut sum = ZERO;
            for &(gi, gj) in terms {
                let (gi, gj) = (usize::from(gi), usize::from(gj));
                if gi > i {
                    break;
                }
                if gj > j {
                    continue;
                }
                let (Some(&x), Some(&y)) =
                    (self.c.get(index(gi, gj)), r.c.get(index(i - gi, j - gj)))
                else {
                    continue;
                };
                if !is_zero(y) {
                    sum = plus(sum, x * y);
                }
            }
            if let Some(c) = r.c.get_mut(k) {
                *c = neg(times(r0, sum));
            }
        }
        r
    }

    /// `self / b`: the product by the reciprocal.
    fn quotient(&self, b: &Self) -> Self {
        self.product(&b.recip())
    }
}

impl<const L: usize> Add for Ser<L> {
    type Output = Self;
    #[inline]
    fn add(self, b: Self) -> Self {
        self.sum(&b)
    }
}

impl<const L: usize> Sub for Ser<L> {
    type Output = Self;
    #[inline]
    fn sub(self, b: Self) -> Self {
        self.difference(&b)
    }
}

impl<const L: usize> Mul for Ser<L> {
    type Output = Self;
    #[inline]
    fn mul(self, b: Self) -> Self {
        self.product(&b)
    }
}

impl<const L: usize> Div for Ser<L> {
    type Output = Self;
    #[inline]
    fn div(self, b: Self) -> Self {
        self.quotient(&b)
    }
}

impl<const L: usize> Ring for Ser<L> {
    fn lift(d: f64) -> Self {
        Self::constant(Ivl::from(d), Self::TOP)
    }

    /// Both quotients by one reciprocal: each is `quotient`'s product by
    /// `d.recip()`, which is the same series both times.
    fn div_pair(self, other: Self, d: Self) -> (Self, Self) {
        let r = d.recip();
        (self.product(&r), other.product(&r))
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp, clippy::indexing_slicing)]

    use super::*;

    fn point(x: f64) -> Ivl {
        Ivl::from(x)
    }

    fn holds(x: Ivl, v: f64) -> bool {
        x.lo <= v && v <= x.hi
    }

    /// The pin's `series_multiply_and_differentiate_as_polynomials`: `(1 + 2 dt + ds)(3 - ds)`
    /// is `3 + 6 dt + 2 ds - 2 dt ds - ds^2`; its `d/dt` is `6 - 2 ds`, its `d/ds`
    /// `2 - 2 dt - 2 ds`; and `(1 + dt)^-1` is `Σ (-dt)^k`.
    #[test]
    fn series_multiply_and_differentiate_as_polynomials() {
        let a = Ser::<LEN>::var_t(point(0.0), 4) * Ser::<LEN>::lift(2.0)
            + Ser::<LEN>::var_s(point(1.0), 4);
        let b = Ser::<LEN>::lift(3.0) - Ser::<LEN>::var_s(point(0.0), 4);
        let p = a * b;
        assert_eq!(p.degree(), 4);
        for (i, j, want) in [
            (0, 0, 3.0),
            (1, 0, 6.0),
            (0, 1, 2.0),
            (1, 1, -2.0),
            (0, 2, -1.0),
            (2, 0, 0.0),
            (3, 1, 0.0),
        ] {
            assert!(holds(p.at(i, j), want), "{i} {j}: {:?}", p.at(i, j));
        }
        let pt = p.deriv_t();
        assert!(holds(pt.at(0, 0), 6.0) && holds(pt.at(0, 1), -2.0) && pt.degree() == 3);
        let ps = p.deriv_s();
        assert!(holds(ps.at(0, 0), 2.0) && holds(ps.at(1, 0), -2.0) && holds(ps.at(0, 1), -2.0));
        let r = Ser::<LEN>::lift(1.0) / Ser::<LEN>::var_t(point(1.0), 6);
        for k in 0..=6 {
            let want = if k % 2 == 0 { 1.0 } else { -1.0 };
            assert!(holds(r.at(k, 0), want), "{k}: {:?}", r.at(k, 0));
        }
        // the exact zeros stay exact: a product of t-only series has no ds terms at all
        let t = Ser::<LEN>::var_t(point(0.5), 5);
        let q = t * t * t;
        assert_eq!(q.at(0, 1), Ivl::new(0.0, 0.0));
        assert_eq!(q.at(2, 1), Ivl::new(0.0, 0.0));
    }

    /// Over a box the coefficients enclose the Taylor coefficients at each of its points.
    #[test]
    fn a_box_series_encloses_every_points_coefficients() {
        let bx = Ser::<LEN>::var_t(Ivl::new(0.25, 0.75), 4);
        let cube = bx * bx * bx;
        for x in [0.25, 0.4, 0.75] {
            let p = Ser::<LEN>::var_t(point(x), 4);
            let c = p * p * p;
            for k in 0..=4 {
                let w = c.at(k, 0).mid();
                assert!(holds(cube.at(k, 0), w), "{x} {k}");
            }
        }
    }

    /// The forms before the capacity and the by-reference bodies (12-01), kept as the
    /// reference: a degree-[`MAX`] table, every operation by value, the tail kept zero.
    mod old {
        use super::super::{LEN, MAX, ZERO, index, is_zero, len, neg, plus, powers, times};
        use scx_num::interval::Ivl;

        #[derive(Clone, Copy)]
        pub(super) struct Ser {
            pub(super) n: usize,
            pub(super) c: [Ivl; LEN],
        }

        impl Ser {
            pub(super) fn constant(x: Ivl, n: usize) -> Self {
                let mut c = [ZERO; LEN];
                c[0] = x;
                Self { n: n.min(MAX), c }
            }
            fn set(&mut self, i: usize, j: usize, x: Ivl) {
                if i + j <= self.n {
                    self.c[index(i, j)] = x;
                }
            }
            pub(super) fn at(&self, i: usize, j: usize) -> Ivl {
                if i + j > self.n {
                    return ZERO;
                }
                self.c[index(i, j)]
            }
            pub(super) fn scale(mut self, x: Ivl) -> Self {
                for c in self.c.iter_mut().take(len(self.n)) {
                    *c = times(*c, x);
                }
                self
            }
            fn cut(mut self, n: usize) -> Self {
                let n = n.min(self.n);
                for x in self.c.iter_mut().skip(len(n)) {
                    *x = ZERO;
                }
                self.n = n;
                self
            }
            pub(super) fn deriv_t(&self) -> Self {
                let n = self.n.saturating_sub(1);
                let mut out = Self::constant(ZERO, n);
                for (i, j) in powers(n) {
                    let x = self.at(i + 1, j);
                    if !is_zero(x) {
                        out.set(i, j, x * Ivl::from((i + 1) as f64));
                    }
                }
                out
            }
            pub(super) fn deriv_s(&self) -> Self {
                let n = self.n.saturating_sub(1);
                let mut out = Self::constant(ZERO, n);
                for (i, j) in powers(n) {
                    let x = self.at(i, j + 1);
                    if !is_zero(x) {
                        out.set(i, j, x * Ivl::from((j + 1) as f64));
                    }
                }
                out
            }
            fn recip(&self) -> Self {
                let n = self.n;
                let mut r = Self::constant(Ivl::from(1.0) / self.c[0], n);
                let r0 = r.c[0];
                for (k, (i, j)) in powers(n).enumerate().skip(1) {
                    let mut sum = ZERO;
                    for gi in 0..=i {
                        for gj in 0..=j {
                            if gi + gj == 0 {
                                continue;
                            }
                            let (x, y) = (self.c[index(gi, gj)], r.c[index(i - gi, j - gj)]);
                            if !is_zero(x) && !is_zero(y) {
                                sum = plus(sum, x * y);
                            }
                        }
                    }
                    r.c[k] = neg(times(r0, sum));
                }
                r
            }
            pub(super) fn add(self, b: Self) -> Self {
                let n = self.n.min(b.n);
                let mut out = self.cut(n);
                for (o, &y) in out.c.iter_mut().zip(&b.c).take(len(n)) {
                    *o = plus(*o, y);
                }
                out
            }
            pub(super) fn sub(self, b: Self) -> Self {
                let n = self.n.min(b.n);
                let mut out = self.cut(n);
                for (o, &y) in out.c.iter_mut().zip(&b.c).take(len(n)) {
                    *o = if is_zero(y) {
                        *o
                    } else if is_zero(*o) {
                        neg(y)
                    } else {
                        *o - y
                    };
                }
                out
            }
            pub(super) fn mul(self, b: Self) -> Self {
                let n = self.n.min(b.n);
                let mut out = Self::constant(ZERO, n);
                for (ka, (ai, aj)) in powers(n).enumerate() {
                    let x = self.c[ka];
                    if is_zero(x) {
                        continue;
                    }
                    for (kb, (bi, bj)) in powers(n - ai - aj).enumerate() {
                        let y = b.c[kb];
                        if is_zero(y) {
                            continue;
                        }
                        let o = &mut out.c[index(ai + bi, aj + bj)];
                        *o = plus(*o, x * y);
                    }
                }
                out
            }
            pub(super) fn div(self, b: Self) -> Self {
                self.mul(b.recip())
            }
        }
    }

    /// A small deterministic generator (xorshift64*).
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
        }
        fn unit(&mut self) -> f64 {
            (self.next() >> 11) as f64 / (1u64 << 53) as f64
        }
        /// A coefficient: exactly zero, a point, a narrow or wide interval, or a tiny one
        /// next to zero (the widening's integer path), of either sign.
        fn coeff(&mut self) -> Ivl {
            let sign = if self.next() & 1 == 0 { 1.0 } else { -1.0 };
            let x = sign * (self.unit() * 4.0 - 1.0);
            match self.next() % 6 {
                0 => ZERO,
                1 => Ivl::from(x),
                2 => Ivl::new(x, x + 1e-12 * self.unit()),
                3 => Ivl::new(x - self.unit(), x + self.unit()),
                4 => Ivl::new(-1e-300 * self.unit(), 1e-299 * self.unit()),
                _ => Ivl::new(1e-290 * self.unit(), 2e-290),
            }
        }
    }

    /// The same series in the old form and at capacity `L` (degree at most its top), or a
    /// lifted constant (degree [`MAX`] old, the top at `L`).
    fn pair<const L: usize>(rng: &mut Rng) -> (old::Ser, Ser<L>) {
        if rng.next().is_multiple_of(8) {
            let x = rng.coeff();
            return (old::Ser::constant(x, MAX), Ser::constant(x, Ser::<L>::TOP));
        }
        let n = (rng.next() % (Ser::<L>::TOP as u64 + 1)) as usize;
        let mut o = old::Ser::constant(ZERO, n);
        let mut s = Ser::<L>::constant(ZERO, n);
        for k in 0..len(n) {
            let x = rng.coeff();
            o.c[k] = x;
            s.c[k] = x;
        }
        // sparse patterns as a patch makes them: a series in `dt` alone or `ds`
        // alone, or most terms zero
        match rng.next() % 4 {
            0 => {
                for (k, &(d, j)) in Ser::<L>::TERMS.iter().enumerate().take(len(n)) {
                    if j != 0 && d > 0 {
                        o.c[k] = ZERO;
                        s.c[k] = ZERO;
                    }
                }
            }
            1 => {
                for (k, &(d, j)) in Ser::<L>::TERMS.iter().enumerate().take(len(n)) {
                    if j != d {
                        o.c[k] = ZERO;
                        s.c[k] = ZERO;
                    }
                }
            }
            2 => {
                for k in 0..len(n) {
                    if !rng.next().is_multiple_of(4) {
                        o.c[k] = ZERO;
                        s.c[k] = ZERO;
                    }
                }
            }
            _ => {}
        }
        // a constant term clear of zero makes a finite reciprocal; keep some that are not
        if !rng.next().is_multiple_of(4) {
            let x = Ivl::new(0.5 + rng.unit(), 2.0 + rng.unit());
            o.c[0] = x;
            s.c[0] = x;
        }
        (o, s)
    }

    /// Every coefficient up to the degree, bit for bit, and the degree, both read up to the
    /// degree the capacity serves ([`MAX`] at full capacity, [`SMALL_TOP`] at the small one).
    fn same<const L: usize>(o: &old::Ser, s: &Ser<L>, what: &str) {
        let served = if L == LEN { MAX } else { SMALL_TOP };
        let n = s.degree().min(served);
        assert_eq!(n, o.n.min(served), "{what}: degree");
        for d in 0..=n {
            for j in 0..=d {
                let (a, b) = (o.at(d - j, j), s.at(d - j, j));
                assert!(
                    a.lo.to_bits() == b.lo.to_bits() && a.hi.to_bits() == b.hi.to_bits(),
                    "{what} at ({}, {j}): {a:?} against {b:?}",
                    d - j
                );
            }
        }
    }

    /// The coefficients at the degree bit for bit, and the lower ones zero.
    fn same_top<const L: usize>(o: &old::Ser, s: &Ser<L>) {
        let served = if L == LEN { MAX } else { SMALL_TOP };
        let n = s.degree();
        assert_eq!(n.min(served), o.n.min(served), "product_top: degree");
        for d in 0..=n.min(served) {
            for j in 0..=d {
                let (a, b) = (o.at(d - j, j), s.at(d - j, j));
                if d == n {
                    assert!(
                        a.lo.to_bits() == b.lo.to_bits() && a.hi.to_bits() == b.hi.to_bits(),
                        "product_top at ({}, {j}): {a:?} against {b:?}",
                        d - j
                    );
                } else {
                    assert_eq!(b, ZERO, "product_top below the degree");
                }
            }
        }
    }

    fn against_old<const L: usize>(seed: u64, pairs: usize) {
        let mut rng = Rng(seed);
        for _ in 0..pairs {
            let (oa, a) = pair::<L>(&mut rng);
            let (ob, b) = pair::<L>(&mut rng);
            let x = rng.coeff();
            same(&oa.add(ob), &(a + b), "add");
            same(&oa.sub(ob), &(a - b), "sub");
            same(&oa.mul(ob), &(a * b), "mul");
            same(&oa.div(ob), &(a / b), "div");
            let (qa, qb) = a.div_pair(a + b, b);
            same(&oa.div(ob), &qa, "div_pair first");
            same(&oa.add(ob).div(ob), &qb, "div_pair second");
            same_top(&oa.mul(ob), &a.product_top(&b));
            same(&oa.deriv_t(), &a.deriv_t(), "deriv_t");
            same(&oa.deriv_s(), &a.deriv_s(), "deriv_s");
            same(&oa.scale(x), &a.scale(x), "scale");
            // a chain, as a patch evaluates: (a b + a) / b - a
            let oc = oa.mul(ob).add(oa).div(ob).sub(oa);
            same(&oc, &((a * b + a) / b - a), "chain");
        }
    }

    /// The capacity forms and the reference operations give the old forms' coefficients,
    /// bit for bit, at full capacity and at the small one, over random series pairs with
    /// exact zeros, points, narrow, wide and tiny coefficients, lifted constants and sparse
    /// patterns (`dt` alone, `ds` alone, mostly zero); the sparse walks, the shared
    /// reciprocal and the top-degree product among them.
    #[test]
    fn the_capacity_forms_are_the_old_ones_bit_for_bit() {
        against_old::<LEN>(0x9e37_79b9_7f4a_7c15, 20_000);
        against_old::<SMALL>(0xd1b5_4a32_d192_ed03, 20_000);
    }
}
