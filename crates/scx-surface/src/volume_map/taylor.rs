// Written for solidcorex. Apache-2.0.
//! A truncated Taylor series in one variable to the third order, `a[k] = f^(k)(t) / k!`:
//! a ring of points with derivatives that a [`VolumeMap`](super::VolumeMap) (written once,
//! over any ring) runs on to carry a curve's first three derivatives through the map by the
//! chain rule, with no formula of its own (the pin's `CrvInVolume::Evaluate` lifts them by
//! hand from the volume's partial derivatives).

use std::ops::{Add, Div, Mul, Neg, Sub};

use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};

/// The order kept: the value and three derivatives.
pub(crate) const TERMS: usize = 4;

/// `a[0] + a[1] h + a[2] h^2 + a[3] h^3`, the terms past `h^3` dropped.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Series(pub(crate) [f64; TERMS]);

impl Series {
    /// The constant `c`.
    pub(crate) const fn constant(c: f64) -> Self {
        Self([c, 0.0, 0.0, 0.0])
    }

    /// The series of a function with value `f` and derivatives `d1`, `d2`, `d3`.
    pub(crate) fn of(f: f64, d: [f64; 3]) -> Self {
        Self([f, d[0], d[1] / 2.0, d[2] / 6.0])
    }

    /// The value and the three derivatives.
    pub(crate) fn derivs(self) -> [f64; TERMS] {
        let [a, b, c, d] = self.0;
        [a, b, 2.0 * c, 6.0 * d]
    }

    /// The series of the derivative, one order short.
    fn derivative(self) -> [f64; TERMS - 1] {
        let [_, b, c, d] = self.0;
        [b, 2.0 * c, 3.0 * d]
    }

    /// The series whose derivative is `d` and whose value is `at`.
    fn integral(at: f64, d: [f64; TERMS - 1]) -> Self {
        let [b, c, e] = d;
        Self([at, b, c / 2.0, e / 3.0])
    }

    /// `sin` and `cos` of the series by `s' = c x'`, `c' = -s x'` (hyperbolic: `c' = s x'`).
    fn turn(self, (s0, c0): (f64, f64), hyperbolic: bool) -> (Self, Self) {
        let x = self.0;
        let (mut s, mut c) = ([s0, 0.0, 0.0, 0.0], [c0, 0.0, 0.0, 0.0]);
        let sign = if hyperbolic { 1.0 } else { -1.0 };
        for k in 1..TERMS {
            let (mut ds, mut dc) = (0.0, 0.0);
            for j in 1..=k {
                let jx = j as f64 * at(&x, j);
                ds += jx * at(&c, k - j);
                dc += jx * at(&s, k - j);
            }
            set(&mut s, k, ds / k as f64);
            set(&mut c, k, sign * dc / k as f64);
        }
        (Self(s), Self(c))
    }
}

fn at(a: &[f64; TERMS], i: usize) -> f64 {
    a.get(i).copied().unwrap_or(0.0)
}

fn set(a: &mut [f64; TERMS], i: usize, v: f64) {
    if let Some(x) = a.get_mut(i) {
        *x = v;
    }
}

impl Add for Series {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let mut r = self.0;
        for (x, y) in r.iter_mut().zip(o.0) {
            *x += y;
        }
        Self(r)
    }
}

impl Sub for Series {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        self + -o
    }
}

impl Neg for Series {
    type Output = Self;
    fn neg(self) -> Self {
        Self(self.0.map(|x| -x))
    }
}

impl Mul for Series {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let mut r = [0.0; TERMS];
        for k in 0..TERMS {
            set(
                &mut r,
                k,
                (0..=k).map(|i| at(&self.0, i) * at(&o.0, k - i)).sum(),
            );
        }
        Self(r)
    }
}

impl Div for Series {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let b0 = o.0[0];
        let mut q = [0.0; TERMS];
        for k in 0..TERMS {
            let lower: f64 = (1..=k).map(|i| at(&o.0, i) * at(&q, k - i)).sum();
            set(&mut q, k, (at(&self.0, k) - lower) / b0);
        }
        Self(q)
    }
}

impl Ring for Series {
    fn lift(d: f64) -> Self {
        Self::constant(d)
    }
}

/// A series stands for one point of the line, as an `f64` does: its ends are its value.
impl Ranged for Series {
    fn ends(self) -> (f64, f64) {
        (self.0[0], self.0[0])
    }
    fn clip(self, _lo: f64, _hi: f64) -> Self {
        self
    }
    fn join(self, other: Self) -> Self {
        if self == other {
            self
        } else {
            Self::undefined()
        }
    }
    fn undefined() -> Self {
        Self([f64::NAN; TERMS])
    }
    fn gap(right: Self, left: Self, _high: f64, _low: f64) -> Self {
        right + left
    }
    fn sqr(self) -> Self {
        self * self
    }
}

impl Trig for Series {
    fn sin_cos(self) -> (Self, Self) {
        self.turn(Trig::sin_cos(self.0[0]), false)
    }
    fn sinh_cosh(self) -> (Self, Self) {
        self.turn(Trig::sinh_cosh(self.0[0]), true)
    }
    fn sqrt(self) -> Self {
        // r^2 = a: r_k = (a_k - sum_{0<i<k} r_i r_{k-i}) / (2 r_0)
        let r0 = Trig::sqrt(self.0[0]);
        let mut r = [r0, 0.0, 0.0, 0.0];
        for k in 1..TERMS {
            let inner: f64 = (1..k).map(|i| at(&r, i) * at(&r, k - i)).sum();
            set(&mut r, k, (at(&self.0, k) - inner) / (2.0 * r0));
        }
        Self(r)
    }
    fn atan2(y: Self, x: Self) -> Self {
        // theta' = (x y' - y x') / (x^2 + y^2), all as series one order short
        let short = |a: [f64; TERMS - 1]| Self([a[0], a[1], a[2], 0.0]);
        let (dx, dy) = (short(x.derivative()), short(y.derivative()));
        let d = (x * dy - y * dx) / (x * x + y * y);
        let [a, b, c, _] = d.0;
        Self::integral(<f64 as Trig>::atan2(y.0[0], x.0[0]), [a, b, c])
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_num::fmath;

    /// The series' derivatives against the closed forms written out.
    fn close(got: Series, want: [f64; TERMS]) {
        let g = got.derivs();
        for k in 0..TERMS {
            assert!(
                (g[k] - want[k]).abs() <= 1e-12 * (1.0 + want[k].abs()),
                "order {k}: {g:?} vs {want:?}"
            );
        }
    }

    fn var(t: f64) -> Series {
        Series([t, 1.0, 0.0, 0.0])
    }

    #[test]
    fn arithmetic_is_the_chain_rule() {
        let t = 0.7;
        // f = t^3 / (1 + t^2)
        let f = var(t) * var(t) * var(t) / (Series::constant(1.0) + var(t) * var(t));
        let q = 1.0 + t * t;
        // (t^3 / q) = t - t / q, so its derivatives are those of t minus those of t / q
        let g = |k: i32| -> f64 {
            // derivatives of t / (1 + t^2)
            match k {
                1 => (1.0 - t * t) / (q * q),
                2 => (2.0 * t * t * t - 6.0 * t) / (q * q * q),
                _ => -6.0 * (t * t * t * t - 6.0 * t * t + 1.0) / (q * q * q * q),
            }
        };
        close(f, [t * t * t / q, 1.0 - g(1), -g(2), -g(3)]);
    }

    #[test]
    fn transcendentals_follow_their_derivatives() {
        let t = 0.4;
        let (s, c) = (var(t) * Series::constant(2.0)).sin_cos();
        let (s2, c2) = fmath::sin_cos(2.0 * t);
        close(s, [s2, 2.0 * c2, -4.0 * s2, -8.0 * c2]);
        close(c, [c2, -2.0 * s2, -4.0 * c2, 8.0 * s2]);
        let (sh, ch) = var(t).sinh_cosh();
        let (h, c) = fmath::sinh_cosh(t);
        close(sh, [h, c, h, c]);
        close(ch, [c, h, c, h]);
        // sqrt(1 + t)
        let r = (Series::constant(1.0) + var(t)).sqrt();
        let a = 1.0 + t;
        let ra = a.sqrt();
        close(r, [ra, 0.5 / ra, -0.25 / (a * ra), 0.375 / (a * a * ra)]);
        // atan2(t, 1) = atan t
        let th = Series::atan2(var(t), Series::constant(1.0));
        let q = 1.0 + t * t;
        close(
            th,
            [
                fmath::atan2(t, 1.0),
                1.0 / q,
                -2.0 * t / (q * q),
                (6.0 * t * t - 2.0) / (q * q * q),
            ],
        );
    }
}
