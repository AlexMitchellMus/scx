// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md §3.3, TE1).
//! The two functions an involute is written with, in `f64` and over any [`Trig`] ring:
//!
//! - [`inv`]`(a) = tan a - a`, the involute function of the pressure angle `a`;
//! - [`roll_angle`]`(u) = u - atan u`, how far an involute has turned from its start on the
//!   base circle when the length unwound is `u` base radii.
//!
//! In `f64` each is the closed form with [`fmath`]'s correctly rounded `tan` and `atan`, one
//! subtraction after. On `[1°, 50°]` that subtraction is exact (Sterbenz: `tan a` lies in
//! `[a, 2a]` there), so [`inv`] is within half an ulp of `tan a`, and the test measures it
//! against a double-double reference in ulps of the result.
//!
//! Over a range ([`inv_over`], [`roll_angle_over`] with an [`Ivl`] or a jet) the closed form
//! loses the cancellation: near zero `tan a` and `a` each carry the range's whole width into
//! a difference that is far smaller. When the argument's range is not one point and lies in
//! `[-1/4, 1/4]` (near the base circle, for a hub flank's roll), the generic forms take the
//! series instead, whose width shrinks with the cube of the argument:
//!
//! - `tan a - a = a^3 (c2 + c3 x + ... + c11 x^9) + a^23 g(x)`, `x = a^2`, with the exact
//!   coefficients `c_n = 2^(2n) (2^(2n) - 1) |B_2n| / (2n)!` (1/3, 2/15, 17/315, ...). The
//!   tail's coefficients are `c_n = 2 (2^(2n) - 1) zeta(2n) / pi^(2n) <= 2 zeta(24) q^n` with
//!   `q = 4/pi^2` for `n >= 12`, so for `0 <= x <= 1/16` every one of `g`, `g'`, `g''` is at
//!   least 0 and at most `2Z q^12/(1 - qx)`, `2Z q^13/(1 - qx)^2` and `4Z q^14/(1 - qx)^3`,
//!   `Z = 1.0000001 >= zeta(24)`.
//! - `u - atan u = u^3 (1/3 - x/5 + ... + x^12/27) + u^29 G(x)`, with
//!   `G(x) = -(1/29 - x/31 + x^2/33 - ...)`. The series of `G`, `G'` and `G''` alternate with
//!   terms falling in size for `x <= 1/16`, so `G` is in `[-1/29, -1/29 + x/31]`, `G'` in
//!   `[0, 1/31]` and `G''` in `[-2/33, 0]`.
//!
//! The tail `h(a) = a^k G(a^2)` is added as `Theta a^k + D (k(k-1)/2) a^(k-2) (a - c)^2`, where
//! `Theta` holds `G`, `b1 = G + (2/k) x G'` and `b2 = G + (4k+2)/(k(k-1)) x G' + 4/(k(k-1))
//! x^2 G''` over the range, `D = [-d, d]` with `d` the width of `Theta`, and `c` the middle of
//! the argument's range. This holds the tail's value and both derivatives for any jet of the
//! argument `a(t)`: `h' = b1 (a^k)'`, and `h''` in `t` is `b1 (a^k)'' + (b2 - b1) k(k-1) a^(k-2)
//! a'^2`; `Theta a^k` holds the first part, and the second term's second derivative has a
//! magnitude at least `k(k-1) |a^(k-2)| a'^2` (every other part of it holds zero, `c` being
//! inside the range), so `D` times it holds the rest. Its value and first derivative hold
//! zero, adding only width.
//!
//! `f64` (and any ring of points) never takes the series: its ends are one point.

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::{Ranged, Trig};

/// The half-width of the range around zero where the generic forms take the series: the
/// tail bounds hold for `x = a^2 <= 1/16`.
pub const SERIES_REACH: f64 = 0.25;

/// `tan a - a`, the involute function of `a` (radians), with [`fmath::tan`].
#[must_use]
pub fn inv(a: f64) -> f64 {
    fmath::tan(a) - a
}

/// `u - atan u`, with [`fmath::atan`]: the angle an involute has turned through from its
/// start on the base circle when `u` base radii are unwound.
#[must_use]
pub fn roll_angle(u: f64) -> f64 {
    u - fmath::atan(u)
}

/// [`inv`] over a ring: `sin a / cos a - a`, or the series with its bounded tail when `a`'s
/// range is not a point and lies within [`SERIES_REACH`] of zero.
///
/// Over `f64` this is the closed form with `sin / cos` in place of `tan`, so it may differ
/// from [`inv`] by an ulp or two of `tan a`; [`inv`] is the `f64` function.
#[must_use]
pub fn inv_over<T: Trig>(a: T) -> T {
    if let Some(xmax) = near_zero(a) {
        inv_series(a, xmax)
    } else {
        let (s, c) = a.sin_cos();
        s / c - a
    }
}

/// [`roll_angle`] over a ring: `u - atan2(u, 1)`, or the series with its bounded tail when
/// `u`'s range is not a point and lies within [`SERIES_REACH`] of zero. Over `f64` it is
/// [`roll_angle`] bit for bit (both `atan`s are correctly rounded).
#[must_use]
pub fn roll_angle_over<T: Trig>(u: T) -> T {
    if let Some(xmax) = near_zero(u) {
        atan_series(u, xmax)
    } else {
        u - T::atan2(u, T::lift(1.0))
    }
}

/// An upper bound of `a^2` over `a`'s range when that range is not a point and lies within
/// [`SERIES_REACH`] of zero.
fn near_zero<T: Ranged>(a: T) -> Option<f64> {
    let (lo, hi) = a.ends();
    if lo < hi && lo >= -SERIES_REACH && hi <= SERIES_REACH {
        let m = Ivl::from(lo.abs().max(hi.abs()));
        Some((m * m).hi)
    } else {
        None
    }
}

/// An enclosure as a constant of the ring.
fn konst<T: Ranged>(i: Ivl) -> T {
    T::lift(i.lo).join(T::lift(i.hi))
}

/// `num / den`, both exact doubles, enclosed.
fn ratio(num: f64, den: f64) -> Ivl {
    Ivl::from(num) / Ivl::from(den)
}

/// The coefficients `c2 ..= c11` of `tan a = a + c2 a^3 + c3 a^5 + ...`, as exact integer
/// ratios (each part below 2^53).
const TAN: [(f64, f64); 10] = [
    (1.0, 3.0),
    (2.0, 15.0),
    (17.0, 315.0),
    (62.0, 2835.0),
    (1382.0, 155_925.0),
    (21844.0, 6_081_075.0),
    (929_569.0, 638_512_875.0),
    (6_404_582.0, 10_854_718_875.0),
    (443_861_162.0, 1_856_156_927_625.0),
    (18_888_466_084.0, 194_896_477_400_625.0),
];

/// The power of `a` the `tan` tail starts at: `c12 a^23`.
const TAN_TAIL: u32 = 23;

/// The last explicit term of `u - atan u` is `u^27 / 27`; the tail starts at `u^29`.
const ATAN_TERMS: u32 = 13;
const ATAN_TAIL: u32 = 29;

fn inv_series<T: Ranged>(a: T, xmax: f64) -> T {
    let x = a.sqr();
    let mut p = T::lift(0.0);
    for &(num, den) in TAN.iter().rev() {
        p = p * x + konst(ratio(num, den));
    }
    let (g, g1, g2) = tan_tail_bounds(xmax);
    a * x * p + tail(a, x, TAN_TAIL, xmax, [g, g1, g2])
}

fn atan_series<T: Ranged>(u: T, xmax: f64) -> T {
    let x = u.sqr();
    let mut p = T::lift(0.0);
    for j in (1..=ATAN_TERMS).rev() {
        let sign = if j % 2 == 1 { 1.0 } else { -1.0 };
        p = p * x + konst(ratio(sign, f64::from(2 * j + 1)));
    }
    let xi = Ivl::new(0.0, xmax);
    let k = f64::from(ATAN_TAIL);
    let g = ratio(-1.0, k) + xi * ratio(1.0, k + 2.0);
    let g1 = Ivl::new(0.0, ratio(1.0, k + 2.0).hi);
    let g2 = Ivl::new(ratio(-2.0, k + 4.0).lo, 0.0);
    u * x * p + tail(u, x, ATAN_TAIL, xmax, [g, g1, g2])
}

/// Enclosures of the `tan` tail's `g`, `g'` and `g''` for `0 <= x <= xmax` (module doc).
fn tan_tail_bounds(xmax: f64) -> (Ivl, Ivl, Ivl) {
    // `Ivl::from(PI)` is below pi, so the quotient's upper end is above 4/pi^2.
    let q = Ivl::from((Ivl::from(4.0) / (Ivl::from(PI) * Ivl::from(PI))).hi);
    let z = Ivl::from(1.000_000_1);
    let two = Ivl::from(2.0);
    let one_less = Ivl::from(1.0) - q * Ivl::new(0.0, xmax);
    let mut q12 = Ivl::from(1.0);
    for _ in 0..12 {
        q12 = q12 * q;
    }
    let g = two * z * q12 / one_less;
    let g1 = two * z * q12 * q / one_less.sqr();
    let g2 = two * two * z * q12 * q * q / (one_less.sqr() * one_less);
    (
        Ivl::new(0.0, g.hi),
        Ivl::new(0.0, g1.hi),
        Ivl::new(0.0, g2.hi),
    )
}

/// `a^k G(a^2)` enclosed with its two derivatives (module doc), `k` odd and at least 3,
/// given enclosures `[G, G', G'']` over `0 <= x <= xmax`.
fn tail<T: Ranged>(a: T, x: T, k: u32, xmax: f64, [g, g1, g2]: [Ivl; 3]) -> T {
    let xi = Ivl::new(0.0, xmax);
    let kf = f64::from(k);
    let kk = Ivl::from(kf) * Ivl::from(kf - 1.0);
    let b1 = g + ratio(2.0, kf) * xi * g1;
    let b2 = g + Ivl::from(4.0 * kf + 2.0) / kk * xi * g1 + Ivl::from(4.0) / kk * xi.sqr() * g2;
    let theta = g.hull(b1).hull(b2);
    let d = (Ivl::from(theta.hi) - Ivl::from(theta.lo)).hi;
    // a^(k-2) = a x^((k-3)/2).
    let mut below = a;
    for _ in 0..(k - 3) / 2 {
        below = below * x;
    }
    let (lo, hi) = a.ends();
    let c = T::lift(0.5 * lo + 0.5 * hi);
    let half_kk = T::lift(kf * (kf - 1.0) / 2.0);
    konst::<T>(theta) * below * x + konst::<T>(Ivl::new(-d, d)) * half_kk * below * (a - c).sqr()
}
