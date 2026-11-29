// Written for solidcorex. Apache-2.0.
//! Truncated Taylor series in one variable over any [`Ring`] (`f64`, [`Ivl`], or a series
//! itself, so that a series in `t` may carry coefficients that are series in `w`), and the
//! equal-area law's closed forms: the area integrand of the order-n section between two
//! planes and the circle's target.
//!
//! From the pin's `blend/fillet_section/tay.rs` (`sm_Tay` and its operations, `sm_TaySqrt`,
//! `sm_TaySinCos`, `sm_PowN`, `sm_GnAreaIntegrand`, `sm_GnTarget`, `sm_GnHalfAngle`,
//! `sm_GnInvert`). Changes: the truncation is a const parameter (the pin fixes five
//! coefficients); the integrand takes `t` in the ring too, so a series in `t` integrates it
//! ([`super::area`]); the target has a series form for half angles below 1, where
//! `sin u - u cos u` cancels; the pin's composite Simpson sum and its cells are not ported:
//! [`super::area`] integrates exactly, with a certified enclosure.

use core::ops::{Add, Div, Mul, Neg, Sub};

use scx_num::interval::Ivl;
use scx_num::ring::{Ring, TayScalar};

/// A series truncated after `N` coefficients, `c[i]` the coefficient of `x^i`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Tay<S, const N: usize> {
    pub(crate) c: [S; N],
}

impl<S: Ring, const N: usize> Tay<S, N> {
    /// Zero.
    pub(crate) fn zero() -> Self {
        Self {
            c: [S::lift(0.0); N],
        }
    }

    /// The constant `x0`.
    pub(crate) fn constant(x0: S) -> Self {
        let mut r = Self::zero();
        r.set(0, x0);
        r
    }

    /// `x0 + x1 x`.
    pub(crate) fn of_terms(x0: S, x1: S) -> Self {
        let mut r = Self::constant(x0);
        r.set(1, x1);
        r
    }

    /// The coefficient of `x^i` (0 past the truncation).
    pub(crate) fn at(&self, i: usize) -> S {
        self.c.get(i).copied().unwrap_or_else(|| S::lift(0.0))
    }

    /// Sets the coefficient of `x^i` (none past the truncation).
    pub(crate) fn set(&mut self, i: usize, v: S) {
        if let Some(x) = self.c.get_mut(i) {
            *x = v;
        }
    }
}

impl<S: Ring, const N: usize> Ring for Tay<S, N> {
    fn lift(d: f64) -> Self {
        Self::constant(S::lift(d))
    }
}

impl<S: Ring, const N: usize> Add for Tay<S, N> {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let mut r = self;
        for (ri, &bi) in r.c.iter_mut().zip(&b.c) {
            *ri = *ri + bi;
        }
        r
    }
}

impl<S: Ring, const N: usize> Sub for Tay<S, N> {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        let mut r = self;
        for (ri, &bi) in r.c.iter_mut().zip(&b.c) {
            *ri = *ri - bi;
        }
        r
    }
}

impl<S: Ring, const N: usize> Neg for Tay<S, N> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::zero() - self
    }
}

impl<S: Ring, const N: usize> Mul for Tay<S, N> {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let mut r = Self::zero();
        for i in 0..N {
            let mut sum = S::lift(0.0);
            for k in 0..=i {
                sum = sum + self.at(k) * b.at(i - k);
            }
            r.set(i, sum);
        }
        r
    }
}

impl<S: Ring, const N: usize> Div for Tay<S, N> {
    type Output = Self;
    /// `q_i = (a_i - sum_{k=1..i} b_k q_(i-k)) / b_0` (an interval `b_0` holding 0 gives
    /// the whole line).
    fn div(self, b: Self) -> Self {
        let mut r = Self::zero();
        let b0 = b.at(0);
        for i in 0..N {
            let mut sum = self.at(i);
            for k in 1..=i {
                sum = sum - b.at(k) * r.at(i - k);
            }
            r.set(i, sum / b0);
        }
        r
    }
}

/// `sqrt(y)`: `r_0 = sqrt(y_0)`, `r_i = (y_i - sum_{k=1..i-1} r_k r_(i-k)) / (2 r_0)`.
pub(crate) fn tay_sqrt<S: TayScalar, const N: usize>(y: &Tay<S, N>) -> Tay<S, N> {
    tay_sqrt_with(y, S::sqrt_s)
}

/// [`tay_sqrt`] with the root of the constant term given, for a coefficient ring that has
/// one of its own (a series in another variable).
pub(crate) fn tay_sqrt_with<S: Ring, const N: usize>(
    y: &Tay<S, N>,
    root: impl Fn(S) -> S,
) -> Tay<S, N> {
    let mut r = Tay::zero();
    r.set(0, root(y.at(0)));
    let two_r0 = S::lift(2.0) * r.at(0);
    for i in 1..N {
        let mut sum = y.at(i);
        for k in 1..i {
            sum = sum - r.at(k) * r.at(i - k);
        }
        r.set(i, sum / two_r0);
    }
    r
}

/// `sin u` and `cos u`, coefficient by coefficient from `(sin u)' = cos u u'` and
/// `(cos u)' = -sin u u'`.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn tay_sin_cos<S: TayScalar, const N: usize>(u: &Tay<S, N>) -> (Tay<S, N>, Tay<S, N>) {
    let mut rs = Tay::zero();
    let mut rc = Tay::zero();
    let (s0, c0) = u.at(0).sin_cos_s();
    rs.set(0, s0);
    rc.set(0, c0);
    for i in 1..N {
        let mut a = S::lift(0.0);
        let mut b = S::lift(0.0);
        for k in 1..=i {
            a = a + S::lift(k as f64) * u.at(k) * rc.at(i - k);
            b = b + S::lift(k as f64) * u.at(k) * rs.at(i - k);
        }
        rs.set(i, a / S::lift(i as f64));
        rc.set(i, (S::lift(0.0) - b) / S::lift(i as f64));
    }
    (rs, rc)
}

/// `a^n`, multiplied up from 1.
pub(crate) fn pow_n<Z: Ring>(a: Z, n: usize) -> Z {
    let mut r = Z::lift(1.0);
    for _ in 0..n {
        r = r * a;
    }
    r
}

/// The area integrand of the order-n section between two planes, `a b' - a' b` over
/// `|e1 x e2|` in the pin's words:
/// `(1 - w)^2 t^(n+1) (1 - t)^(n+1) ((n + 2) d1 d2 + t (1 - t) w (2 - w)) / (D^2 d1^2 d2^2)`
/// with `D = (1 - t)^(n+1) + t^(n+1)`, `d1 = 1 - w + w t` and `d2 = 1 - w t`. Its integral
/// over `[0, 1]` is `I(w)`, twice the area the section takes off the corner over the ball's
/// radius squared, at the section's own half angle (61 §4.4).
pub(crate) fn area_integrand<Z: Ring>(n: usize, t: Z, w: Z) -> Z {
    let (num, den) = area_parts(n, t, Z::lift(1.0) - t, w, Z::lift);
    num / (den * den)
}

/// [`area_integrand`] as its numerator and the root of its denominator, `(num, den)` with
/// the integrand `num / den^2`, in any arithmetic with `+ - *` (a complex box has no
/// division), with `u = 1 - t` given (an interval `u` taken apart from `t` keeps its
/// relative accuracy near `t = 1`); `lift` makes a constant.
pub(crate) fn area_parts<Z>(n: usize, t: Z, u: Z, w: Z, lift: impl Fn(f64) -> Z) -> (Z, Z)
where
    Z: Copy + Add<Output = Z> + Sub<Output = Z> + Mul<Output = Z>,
{
    let one = lift(1.0);
    let power = |a: Z| (0..=n).fold(one, |r, _| r * a);
    let tn = power(t);
    let un = power(u);
    let d = un + tn;
    // 1 - w + w t as 1 - w u, which does not cancel near t = 1 when w is far below 0
    let d1 = one - w * u;
    let d2 = one - w * t;
    let v = one - w;
    let num = v * v * tn * un * (lift((n + 2) as f64) * d1 * d2 + t * u * w * (lift(2.0) - w));
    (num, d * d1 * d2)
}

/// The integral the ball's circle gives for half the angle `u` between its radii,
/// `(sin u - u cos u) / sin^3 u`: twice the area between the arc and the corner over `r^2`,
/// `cot(a/2) - (pi - a)/2` over `cot(a/2) cos^2(a/2)` at the wedge `a = pi - 2u`.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn target<S: TayScalar, const N: usize>(u: &Tay<S, N>) -> Tay<S, N> {
    let (s, c) = tay_sin_cos(u);
    (s - *u * c) / (s * s * s)
}

/// [`target`] at a point `u` in `(0, pi/2)`, enclosed. Below 1 the numerator is its
/// alternating series `sum_k (-1)^(k+1) 2k u^(2k+1) / (2k+1)!`, whose terms fall from the
/// first (their ratio is `u^2 / (k (2k + 3))`), so the error is below the first term left
/// out: the closed form cancels there.
#[cfg(test)]
pub(crate) fn target_enclosed(u: f64) -> Ivl {
    target_over(Ivl::from(u))
}

/// [`target_enclosed`] over every `u` of an interval inside `(0, pi/2)`.
pub(crate) fn target_over(x: Ivl) -> Ivl {
    let u = x.hi;
    let (s, c) = x.sin_cos_s();
    let num = if u < 1.0 {
        let u2 = x * x;
        let mut term = x * u2 * Ivl::from(2.0) / Ivl::from(6.0); // k = 1
        let mut sum = Ivl::from(0.0);
        let mut k = 1.0_f64;
        let mut plus = true;
        // 13 terms leave a remainder below u^29 / 10^29
        for _ in 0..13 {
            sum = if plus { sum + term } else { sum - term };
            plus = !plus;
            // term_(k+1) / term_k = u^2 (k + 1) / (k (2k + 2)(2k + 3))
            let ratio = u2 * Ivl::from(k + 1.0) / Ivl::from(k * (2.0 * k + 2.0) * (2.0 * k + 3.0));
            term = term * ratio;
            k += 1.0;
        }
        let rest = term.mag();
        sum + Ivl::new(-rest, rest)
    } else {
        s - x * c
    };
    num / (s * s * s)
}

/// `u = acos(x) / 2` with its derivatives, `u' = -x' / (2 sqrt(1 - x^2))` (the pin's
/// `sm_GnHalfAngle`: the half angle along `s` from the cosine between the radii, for the
/// certificate's series of the weight).
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn half_angle<S: TayScalar, const N: usize>(x: &Tay<S, N>) -> Tay<S, N> {
    let q = tay_sqrt(&(Tay::lift(1.0) - *x * *x));
    let mut dx = Tay::zero();
    for i in 0..N.saturating_sub(1) {
        dx.set(i, x.at(i + 1) * S::lift((i + 1) as f64));
    }
    let v = dx / q;
    let mut u = Tay::zero();
    u.set(0, x.at(0).acos_s() * S::lift(0.5));
    for i in 1..N {
        u.set(i, (S::lift(0.0) - v.at(i - 1)) / S::lift(2.0 * i as f64));
    }
    u
}

/// `w(s)` from `I(w(s)) = T(s)` (the pin's `sm_GnInvert`): `T_i` is the coefficient of
/// `s^i` in `sum_m d_m dw^m` with `d_m = I^(m)(w0) / m!`, in which `w_i` enters only
/// through `d_1 w_i`.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn invert<S: Ring, const N: usize>(tg: &Tay<S, N>, d: &Tay<S, N>, w0: S) -> Tay<S, N> {
    let mut dw = Tay::zero();
    for i in 1..N {
        let mut p = S::lift(0.0);
        let mut pow = dw;
        for m in 2..=i {
            pow = pow * dw;
            p = p + d.at(m) * pow.at(i);
        }
        dw.set(i, (tg.at(i) - p) / d.at(1));
    }
    dw.set(0, w0);
    dw
}
