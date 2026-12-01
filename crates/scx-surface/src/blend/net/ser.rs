// Written for solidcorex. Apache-2.0.
//! [`Ser`]: a truncated Taylor series in one variable `sigma` whose coefficients are
//! intervals, each enclosing the coefficient at every point of a run of spine parameters;
//! and [`D1`], a value with its first partials in `u` and `v`, over any such ring.
//!
//! The coefficient `k` of a [`Ser`] encloses `f^(k)(t) / k!` for every `t` of the run (the
//! series about `t`, `sigma = t' - t`). Seeded so, every operation is the point formula
//! (the truncated Cauchy product; a function of one value its Taylor series about the
//! constant term composed with the rest) run on intervals, so by inclusion the result's
//! coefficients hold each point's. The reciprocal and the square root take their
//! derivatives over the constant term's interval, which holds the value at every point.
//!
//! [`Ranged`] is a jet's: the range is the constant term's, `clip` clips it, `join` is the
//! hull, `gap` a constant, `undefined` the whole line. The certificate never joins two
//! pieces (a NURBS support's box lies in one knot span, `super::super::station::in_piece`),
//! so a join only ever meets equal series.

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::ops::{Add, Div, Mul, Neg, Sub};

use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::trig::Ranged;

/// The coefficients held: `sigma^0` to `sigma^4`, what the cubic Hermite remainder reads.
pub(in crate::blend) const K: usize = 5;

/// A truncated series in `sigma` with interval coefficients (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Ser {
    pub(super) c: [Ivl; K],
}

fn zero() -> Ivl {
    Ivl::from(0.0)
}

impl Ser {
    /// The constant enclosed by `x`.
    pub(super) fn constant(x: Ivl) -> Self {
        let mut c = [zero(); K];
        c[0] = x;
        Self { c }
    }

    /// The series of the given coefficients.
    pub(super) const fn of(c: [Ivl; K]) -> Self {
        Self { c }
    }

    /// The coefficient `k`, zero past the last.
    pub(super) fn at(&self, k: usize) -> Ivl {
        self.c.get(k).copied().unwrap_or_else(zero)
    }

    /// The constant term.
    pub(super) const fn value(&self) -> Ivl {
        self.c[0]
    }

    /// `Σ_k f[k] (self - self(0))^k`, `f[k]` an enclosure of the function's `k`-th Taylor
    /// coefficient over the constant term.
    fn compose(self, f: [Ivl; K]) -> Self {
        let mut h = self;
        h.c[0] = zero();
        let mut out = Self::constant(f[K - 1]);
        for &fk in f.iter().take(K - 1).rev() {
            out = out * h;
            out.c[0] = out.c[0] + fk;
        }
        out
    }

    /// `1 / self`: whole where the value may hold zero.
    fn recip(self) -> Self {
        let r = Ivl::from(1.0) / self.value();
        let mut f = [zero(); K];
        let mut g = r;
        for fk in &mut f {
            *fk = g;
            g = -(g * r);
        }
        self.compose(f)
    }

    /// The square root: the binomial series about the constant term, whole where it may be
    /// zero or below.
    pub(super) fn sqrt(self) -> Self {
        let a = self.value();
        if !(a.lo > 0.0) {
            return Self::undefined();
        }
        let r = a.sqrt();
        let mut f = [zero(); K];
        let mut g = r;
        for (k, fk) in f.iter_mut().enumerate() {
            *fk = g;
            // binom(1/2, k + 1) / binom(1/2, k) = (1/2 - k) / (k + 1)
            g = g * (Ivl::from(0.5 - k as f64) / Ivl::from((k + 1) as f64)) / a;
        }
        let mut out = self.compose(f);
        out.c[0] = r;
        out
    }

    /// Every coefficient finite.
    pub(super) fn is_finite(&self) -> bool {
        self.c.iter().all(|x| x.is_finite())
    }
}

impl Add for Ser {
    type Output = Self;
    fn add(mut self, o: Self) -> Self {
        for (x, y) in self.c.iter_mut().zip(o.c) {
            *x = *x + y;
        }
        self
    }
}

impl Sub for Ser {
    type Output = Self;
    fn sub(mut self, o: Self) -> Self {
        for (x, y) in self.c.iter_mut().zip(o.c) {
            *x = *x - y;
        }
        self
    }
}

/// Exact: every coefficient negated.
impl Neg for Ser {
    type Output = Self;
    fn neg(mut self) -> Self {
        for x in &mut self.c {
            *x = -*x;
        }
        self
    }
}

impl Mul for Ser {
    type Output = Self;
    /// Each coefficient `k` sums `self[i] o[k - i]` for `i` up to `k` in order, skipping zero
    /// terms; the loops walk both arrays by index (`o`'s backwards), no bounds checks.
    fn mul(self, o: Self) -> Self {
        let mut c = [zero(); K];
        for (k, out) in c.iter_mut().enumerate() {
            let mut s: Option<Ivl> = None;
            for (&x, &y) in self.c.iter().take(k + 1).zip(o.c.iter().take(k + 1).rev()) {
                if (x.lo == 0.0 && x.hi == 0.0) || (y.lo == 0.0 && y.hi == 0.0) {
                    continue;
                }
                let t = x * y;
                s = Some(s.map_or(t, |s| s + t));
            }
            *out = s.unwrap_or_else(zero);
        }
        Self { c }
    }
}

impl Div for Ser {
    type Output = Self;
    #[allow(
        clippy::suspicious_arithmetic_impl,
        reason = "a quotient is the product by the reciprocal series"
    )]
    fn div(self, o: Self) -> Self {
        if o.c.iter().skip(1).all(|x| x.lo == 0.0 && x.hi == 0.0) {
            let d = o.value();
            return Self {
                c: self.c.map(|x| x / d),
            };
        }
        self * o.recip()
    }
}

impl Ring for Ser {
    fn lift(d: f64) -> Self {
        Self::constant(Ivl::from(d))
    }
}

impl Ranged for Ser {
    fn ends(self) -> (f64, f64) {
        self.value().ends()
    }

    fn clip(mut self, lo: f64, hi: f64) -> Self {
        self.c[0] = self.c[0].clip(lo, hi);
        self
    }

    fn join(mut self, other: Self) -> Self {
        for (x, y) in self.c.iter_mut().zip(other.c) {
            *x = x.hull(y);
        }
        self
    }

    fn undefined() -> Self {
        Self {
            c: [Ivl::whole(); K],
        }
    }

    fn gap(_right: Self, _left: Self, high: f64, low: f64) -> Self {
        Self::constant(Ivl::from(high) - Ivl::from(low))
    }

    fn sqr(self) -> Self {
        let mut out = self * self;
        out.c[0] = self.value().sqr();
        out
    }
}

/// A value with its first partials in `u` and `v`: forward differentiation over `T`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct D1<T> {
    pub(super) f: T,
    pub(super) u: T,
    pub(super) v: T,
}

impl<T: Ring> D1<T> {
    /// The variable `u` (`axis` 0) or `v` (1) at `x`: slope one.
    pub(super) fn variable(x: T, axis: usize) -> Self {
        let (zero, one) = (T::lift(0.0), T::lift(1.0));
        if axis == 0 {
            Self {
                f: x,
                u: one,
                v: zero,
            }
        } else {
            Self {
                f: x,
                u: zero,
                v: one,
            }
        }
    }
}

impl<T: Ring> Add for D1<T> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self {
            f: self.f + o.f,
            u: self.u + o.u,
            v: self.v + o.v,
        }
    }
}

impl<T: Ring> Sub for D1<T> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self {
            f: self.f - o.f,
            u: self.u - o.u,
            v: self.v - o.v,
        }
    }
}

impl<T: Ring + Neg<Output = T>> Neg for D1<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            f: -self.f,
            u: -self.u,
            v: -self.v,
        }
    }
}

impl<T: Ring> Mul for D1<T> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self {
            f: self.f * o.f,
            u: self.f * o.u + self.u * o.f,
            v: self.f * o.v + self.v * o.f,
        }
    }
}

impl<T: Ring> Div for D1<T> {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let q = self.f / o.f;
        Self {
            f: q,
            u: (self.u - q * o.u) / o.f,
            v: (self.v - q * o.v) / o.f,
        }
    }
}

impl<T: Ring> Ring for D1<T> {
    fn lift(d: f64) -> Self {
        Self {
            f: T::lift(d),
            u: T::lift(0.0),
            v: T::lift(0.0),
        }
    }
}

impl<T: Ranged> Ranged for D1<T> {
    fn ends(self) -> (f64, f64) {
        self.f.ends()
    }

    fn clip(mut self, lo: f64, hi: f64) -> Self {
        self.f = self.f.clip(lo, hi);
        self
    }

    fn join(self, other: Self) -> Self {
        Self {
            f: self.f.join(other.f),
            u: self.u.join(other.u),
            v: self.v.join(other.v),
        }
    }

    fn undefined() -> Self {
        Self {
            f: T::undefined(),
            u: T::undefined(),
            v: T::undefined(),
        }
    }

    fn gap(right: Self, left: Self, high: f64, low: f64) -> Self {
        Self {
            f: T::gap(right.f, left.f, high, low),
            u: T::lift(0.0),
            v: T::lift(0.0),
        }
    }

    fn sqr(self) -> Self {
        let two = T::lift(2.0);
        Self {
            f: self.f.sqr(),
            u: two * self.f * self.u,
            v: two * self.f * self.v,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `sqrt(1 + s)` and `1 / (2 + s)` against their closed series at a point.
    #[test]
    fn series_match_closed_forms() {
        let s = Ser::of([Ivl::from(1.0), Ivl::from(1.0), zero(), zero(), zero()]);
        let r = s.sqrt();
        let want = [1.0, 0.5, -0.125, 0.0625, -0.039_062_5];
        for (k, &w) in want.iter().enumerate() {
            let c = r.at(k);
            assert!(c.lo <= w && w <= c.hi && c.hi - c.lo < 1e-14, "{k}: {c:?}");
        }
        let q = Ser::lift(1.0) / (Ser::lift(1.0) + s);
        let want = [0.5, -0.25, 0.125, -0.0625, 0.031_25];
        for (k, &w) in want.iter().enumerate() {
            let c = q.at(k);
            assert!(c.lo <= w && w <= c.hi, "{k}: {c:?}");
        }
    }

    /// The product before the index walk (12-01), kept as the reference.
    fn old_mul(a: Ser, o: Ser) -> Ser {
        let mut c = [zero(); K];
        for (k, out) in c.iter_mut().enumerate() {
            let mut s: Option<Ivl> = None;
            for (i, &x) in a.c.iter().enumerate().take(k + 1) {
                let y = o.at(k - i);
                if (x.lo == 0.0 && x.hi == 0.0) || (y.lo == 0.0 && y.hi == 0.0) {
                    continue;
                }
                let t = x * y;
                s = Some(s.map_or(t, |s| s + t));
            }
            *out = s.unwrap_or_else(zero);
        }
        Ser { c }
    }

    /// The index walk's product is the old one's, bit for bit, over random pairs with exact
    /// zeros, points, narrow, wide and tiny coefficients (next to zero), of either sign.
    #[test]
    fn the_index_walk_product_is_the_old_one_bit_for_bit() {
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = move || {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state.wrapping_mul(0x2545_f491_4f6c_dd1d)
        };
        let mut coeff = || {
            let r = next();
            let u = (next() >> 11) as f64 / (1u64 << 53) as f64;
            let x = if r & 1 == 0 {
                4.0 * u - 1.0
            } else {
                1.0 - 4.0 * u
            };
            match (r >> 1) % 6 {
                0 => zero(),
                1 => Ivl::from(x),
                2 => Ivl::new(x, x + 1e-12 * u),
                3 => Ivl::new(x - u, x + 2.0 * u),
                4 => Ivl::new(-1e-300 * u, 1e-299 * u),
                _ => Ivl::new(1e-290 * u, 2e-290),
            }
        };
        let bits = |s: Ser| s.c.map(|x| (x.lo.to_bits(), x.hi.to_bits()));
        for _ in 0..50_000 {
            let a = Ser::of(core::array::from_fn(|_| coeff()));
            let b = Ser::of(core::array::from_fn(|_| coeff()));
            assert_eq!(bits(a * b), bits(old_mul(a, b)), "{a:?} {b:?}");
        }
    }
}
