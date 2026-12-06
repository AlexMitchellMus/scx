// Written for solidcorex. Apache-2.0.
//! `cbrt` and `hypot`.

use super::accurate;
use super::dd;
use super::tables::{CBRT2, CBRT4};
use crate::eft::{fast_two_sum, two_prod};

/// `cbrt(x)`: `x = 2^(3q + r) m` with `m` in `[1, 2)`, and `cbrt(m 2^r)` from
/// [`fast_cbrt`] when its rounding test passes, else from [`cbrt_dd`] when its test
/// ([`DD_ERR`]) passes, else the exact search. The result, at least `2^-358`, is normal,
/// and the scaling exact.
pub(super) fn cbrt(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 || x.is_infinite() {
        return x;
    }
    let a = x.abs();
    let (a, bias) = if a < f64::MIN_POSITIVE {
        (a * dd::pow2(54), -18)
    } else {
        (a, 0)
    };
    let e = dd::exponent(a);
    // The mantissa, by its bits (2^-e is not a normal double for e = 1023).
    let m = f64::from_bits((a.to_bits() & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    let (q, r) = (e.div_euclid(3), e.rem_euclid(3));
    let (hi, lo) = fast_cbrt(m, r);
    let p = dd::pow2(q + bias);
    let root = if dd::rounds_to_hi(hi, lo, FAST_TEST) {
        hi
    } else {
        cbrt_slow(x.abs(), m, r, p)
    };
    (root * p).copysign(x)
}

/// [`cbrt_dd`]'s root of `m 2^r`, rounded when its test passes, else the double nearest
/// `cbrt(a) / p` by the exact search (`a = m 2^r p^3`).
#[inline(never)]
fn cbrt_slow(a: f64, m: f64, r: i32, p: f64) -> f64 {
    let (h, l) = cbrt_dd(m, r);
    dd::round_or(h, l, DD_ERR, || accurate::cbrt_exact(a, h * p) / p)
}

/// The relative error of [`cbrt_dd`], twice its bound of `2^-96`: Halley's steps leave
/// `y` within `2^-51` (rounding), so Newton's step leaves `2^-102`; the residual's
/// double-double product and sum are within a few `2^-104` of `m` and enter divided by
/// `3 y^2`, and the correction's division and the table's product add `2^-104` each.
const DD_ERR: f64 = 2.524_354_896_707_238e-29; // 2^-95

/// `cbrt(m 2^r)` as a double-double whose high part is the rounded result, for `m` in
/// `[1, 2)` and `r` in `0..3`: `cbrt(m)` from a quadratic start and two Halley steps in
/// doubles, then one Newton step in double-double, times `2^(r/3)` from the table.
fn cbrt_dd(m: f64, r: i32) -> (f64, f64) {
    // m^(1/3) within 1e-3, then Halley's step twice (cubic: 1e-9, then rounding).
    let mut y = 0.6221 + m * (0.4369 - 0.059 * m);
    for _ in 0..2 {
        let y3 = y * y * y;
        y *= (y3 + 2.0 * m) / (2.0 * y3 + m);
    }
    // One Newton step on the exact residual: y + d with d = -(y^3 - m) / (3 y^2).
    let y2 = two_prod(y, y);
    let y3 = dd::mul(y2, (y, 0.0));
    let res = dd::add(y3, (-m, 0.0));
    let d = -(res.0 + res.1) / (3.0 * y2.0);
    let root = fast_two_sum(y, d);
    match r {
        0 => root,
        1 => dd::mul(root, CBRT2),
        _ => dd::mul(root, CBRT4),
    }
}

/// The rounding-test constant for [`fast_cbrt`]: `1 + 2^-9`, good for
/// `eps < 2^-54 (1 - (1 + 2^-53)/(1 + 2^-9)) = 2^-63.01` ([`dd::rounds_to_hi`]). The
/// fast path's error against the true root is at most `2^-65`: a margin of 4. The test
/// fails for about 0.2% of arguments.
const FAST_TEST: f64 = 1.001_953_125;

/// `cbrt(m 2^r)` for `m` in `[1, 2)` and `r` in `0..3`, as an unevaluated `hi + lo` with
/// relative error at most `2^-65`, in doubles alone. A start `y0` on the grid `2^-16`
/// has at most 17 bits, so `y0^3` (51 bits) and `m 2^r - y0^3` (Sterbenz) are exact, and
/// `cbrt(m 2^r) = y0 (1 + t)^(1/3)` with `t = (m 2^r - y0^3)/y0^3` is `y0` plus a
/// correction from four terms of the binomial series.
///
/// Error: the start (a degree-4 fit to `cbrt` on `[1, 2]`, relative error `2^-16.2`
/// at most, sampled at 10^5 points, times `2^(r/3)` in a double) then the rounding to the
/// grid (`2^-17` absolute, `y0 >= 1 - 2^-16`) leave `|t| <= 3 (2^-16.2 + 2^-17) < 2^-13.9`. The
/// series' truncation is `22/729 |t|^5 < 2^-74`. The correction is below
/// `2^-15.5 y0`, and its roundings (`t`'s division, the coefficient `1/3`, the Horner
/// sum and two products: five units of `2^-53`) are within `2^-66.2 y0`.
#[inline]
fn fast_cbrt(m: f64, r: i32) -> (f64, f64) {
    // Rounding to the grid 2^-16: ROUND has ulp 2^-16 (1.5 2^36), y below 2^35.
    const ROUND: f64 = 103_079_215_104.0;
    let (scale, cr) = match r {
        0 => (1.0, 1.0),
        1 => (2.0, CBRT2.0),
        _ => (4.0, CBRT4.0),
    };
    let y = cr
        * (0.509_248_133_549_24
            + m * (0.711_742_386_602_599_6
                + m * (-0.293_954_118_084_835_07
                    + m * (0.083_079_035_479_642_42 - m * 0.010_102_212_336_340_12))));
    let y0 = (y + ROUND) - ROUND;
    let y3 = y0 * y0 * y0;
    let t = (m * scale - y3) / y3;
    let p = 1.0 / 3.0 + t * (-1.0 / 9.0 + t * (5.0 / 81.0 - t * (10.0 / 243.0)));
    fast_two_sum(y0, y0 * (t * p))
}

/// `sqrt(x^2 + y^2)` without overflow or underflow on the way, correctly rounded: the
/// double-double root when its test ([`HYPOT_ERR`]) passes, else the exact search (also
/// for exact midpoints).
pub(super) fn hypot(x: f64, y: f64) -> f64 {
    let (a, b) = (x.abs(), y.abs());
    if a == f64::INFINITY || b == f64::INFINITY {
        return f64::INFINITY;
    }
    if a.is_nan() || b.is_nan() {
        return f64::NAN;
    }
    let (mn, mx) = if a > b { (b, a) } else { (a, b) };
    // Below 2^-60 of the larger, the smaller changes nothing (and covers mn == 0): the
    // root is mx (1 + t^2/2) with t^2/2 below 2^-120, short of the half-gap above mx
    // (2^-54 mx, or 2^-1075 for an mx below 2^-962, where the product may round).
    if mn <= mx * dd::pow2(-60) {
        return mx;
    }
    // Keep the squares and their error terms inside the normal range.
    let k = dd::exponent(mx);
    let s = if (-450..=450).contains(&k) { 0 } else { -k };
    let (sx, sn) = (dd::scale(mx, s), dd::scale(mn, s));
    let sum = dd::add(two_prod(sx, sx), two_prod(sn, sn));
    let (h, l) = dd::sqrt(sum);
    // Unscaled, the root lies in [2^-450, 2^452): h is the result when the test passes.
    if s == 0 && dd::rounds_to_hi(h, l, HYPOT_TEST) {
        return h;
    }
    hypot_slow(x, y, s, h, l)
}

/// The unit vector `(x, y) / sqrt(x^2 + y^2)`, each component correctly rounded (to nearest,
/// ties to even), for finite `x` and `y` not both zero; any magnitude (no overflow or
/// underflow on the way). PF1607, research 95 D1.
///
/// With `mx` the larger magnitude and `mn` the smaller:
/// - `mn <= 2^-60 mx` (also `mn = 0`): the ratio `t = mn / mx` is at most `2^-60`, so the
///   true components are `sign 1 / sqrt(1 + t^2)`, within `2^-121` below 1 (and 1 rounds
///   them: the half-gap below 1 is `2^-54`), and `sign t (1 - e)` with `0 <= e <= 2^-121`.
///   The second is `t` correctly rounded (one division) unless a midpoint lies in
///   `(t (1 - e), t]`: for a normal result none can (a quotient of two 53-bit significands
///   that is not a midpoint lies at least `2^-108` relative from one, and none is one, a
///   midpoint having 54 significant bits); for a subnormal one the gap from a midpoint to
///   any other such quotient is at least `2^-1128`, above `t e < 2^-1143`, so only `t`
///   equal to a midpoint matters, decided exactly ([`accurate::is_midpoint_ratio`]), and
///   rounds toward zero (the true value lies just below it).
/// - otherwise, scaled by `2^-exponent(mx)` (exact: both scaled values are normal), the
///   double-double root `(h, l)` of the sum of the exact squares (as [`hypot`]), and each
///   component `c / (h + l)` in double-double, rounded once when its test ([`UNIT_ERR`])
///   passes. When it fails (within about `2^-98` of a midpoint), the exact search
///   ([`accurate::unit_exact`]) compares `c^2` with `mid^2 (x^2 + y^2)` for the midpoints
///   either side, exactly: one deterministic answer, decided as part of the algorithm.
pub(crate) fn unit2(x: f64, y: f64) -> (f64, f64) {
    let (a, b) = (x.abs(), y.abs());
    let x_larger = a >= b;
    let (mx, mn) = if x_larger { (a, b) } else { (b, a) };
    let (big, small) = if mn <= mx * dd::pow2(-60) {
        let t = mn / mx;
        let small = if t < f64::MIN_POSITIVE && t > 0.0 && accurate::is_midpoint_ratio(mn, mx, t) {
            // t is a midpoint, rounded to even; the true value lies just below it.
            accurate::below_midpoint(mn, mx, t)
        } else {
            t
        };
        (1.0, small)
    } else {
        let k = -dd::exponent(mx);
        let (sx, sn) = (dd::scale(mx, k), dd::scale(mn, k));
        let sum = dd::add(two_prod(sx, sx), two_prod(sn, sn));
        let root = dd::sqrt(sum);
        let comp = |c: f64| {
            let (qh, ql) = dd::div((c, 0.0), root);
            dd::round_or(qh, ql, UNIT_ERR, || accurate::unit_exact(c, sx, sn, qh))
        };
        (comp(sx), comp(sn))
    };
    let (ux, uy) = if x_larger { (big, small) } else { (small, big) };
    (ux.copysign(x), uy.copysign(y))
}

/// The relative error of [`unit2`]'s double-double quotient, twice its bound of `2^-99`: the
/// root as [`HYPOT_ERR`] states (within `2^-103` of the true root), and the division's
/// correction step (its residual exact to `2^-106`, the root's low part and the final
/// division adding below `2^-104`).
const UNIT_ERR: f64 = 3.155_443_620_884_047_2e-30; // 2^-98

/// [`hypot`]'s scaled roots, and the exact search when the test fails.
#[inline(never)]
fn hypot_slow(x: f64, y: f64, s: i32, h: f64, l: f64) -> f64 {
    dd::round_scaled_or(h, l, HYPOT_ERR, -s, || {
        accurate::hypot_exact(x.abs(), y.abs(), dd::round_scaled(h, l, -s))
    })
}

/// The relative error of [`hypot`]'s double-double root, twice its bound of `2^-99`:
/// the squares are exact, their sum (both positive) within `2^-104`, and the root's
/// Newton step from a correctly rounded `sqrt` within `2^-104` more (its residual is
/// exact to `2^-106` of the sum, the correction's division and the step's truncation,
/// below `2^-108`, add little), all well inside `2^-99`.
const HYPOT_ERR: f64 = 3.155_443_620_884_047_2e-30; // 2^-98

/// [`HYPOT_ERR`] as [`dd::round_or`] takes it.
const HYPOT_TEST: f64 = 1.0 + HYPOT_ERR * 18_014_398_509_481_984.0;

#[cfg(test)]
mod tests {
    use super::super::fast_check::{Stats, count, hard_cases, log_uniform, ulps};
    use super::*;
    use crate::hash::Rng;

    /// `cbrt` against its double-double path alone, bit for bit.
    fn check(x: f64, st: &mut Stats) {
        let got = cbrt(x);
        if x.is_nan() || x == 0.0 || x.is_infinite() {
            assert_eq!(
                got.to_bits(),
                if x.is_nan() { f64::NAN } else { x }.to_bits()
            );
            return;
        }
        // The same split as cbrt's.
        let a = x.abs();
        let (a, bias) = if a < f64::MIN_POSITIVE {
            (a * dd::pow2(54), -18)
        } else {
            (a, 0)
        };
        let e = dd::exponent(a);
        let m = f64::from_bits((a.to_bits() & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
        let (q, r) = (e.div_euclid(3), e.rem_euclid(3));
        let slow = cbrt_dd(m, r);
        let p = dd::pow2(q + bias);
        let want = (cbrt_slow(x.abs(), m, r, p) * p).copysign(x);
        assert_eq!(got.to_bits(), want.to_bits(), "cbrt({x:e})");
        let (hi, lo) = fast_cbrt(m, r);
        st.add((hi, lo), dd::rounds_to_hi(hi, lo, FAST_TEST), slow);
    }

    fn run(n: u64) {
        let mut st = Stats::default();
        let mut r = Rng::new(0x2195_CB27);
        for i in 0..n {
            let x = match i % 4 {
                // every finite double, subnormals included
                0 => loop {
                    let v = f64::from_bits(r.next_u64());
                    if v.is_finite() {
                        break v;
                    }
                },
                // the cubic's scales
                1 => log_uniform(&mut r, -60.0, 60.0),
                // near exact cubes, where the root sits on or next to a double
                2 => {
                    let k = (r.next_u64() % (1 << 17)) as f64 + 1.0;
                    let c = dd::scale(k * k * k, (r.next_u64() % 600) as i32 - 300);
                    ulps(c, (r.next_u64() % 9) as i64 - 4)
                }
                // near the ends of each binade of m and of 2^r
                _ => {
                    let e = (r.next_u64() % 2000) as i32 - 1000;
                    ulps(dd::pow2(e), (r.next_u64() % 64) as i64 - 32)
                }
            };
            check(x, &mut st);
        }
        for x in hard_cases("cbrt") {
            check(x, &mut st);
        }
        st.report("cbrt");
    }

    #[test]
    fn fast_path_changes_no_bit() {
        run(count(20_000));
    }

    /// `hypot` against the reference, bit for bit: random pairs over the exponent range
    /// (subnormals and the scaled paths included), Pythagorean pairs whose root is a
    /// double, and pairs `(3k, 4k)` whose root `5k` is a midpoint (a tie to even).
    #[test]
    fn hypot_rounds_correctly() {
        let mut r = Rng::new(0x2195_4790);
        let check = |a: f64, b: f64| {
            // (the reference leaves zeros and infinities to C99)
            let Some(want) = scx_testkit::mp::hypot(a, b) else {
                return;
            };
            assert_eq!(hypot(a, b).to_bits(), want.to_bits(), "hypot({a:e}, {b:e})");
        };
        for i in 0..count(20_000) {
            let a = log_uniform(&mut r, -1074.0, 1023.0);
            let b = match i % 3 {
                0 => log_uniform(&mut r, -1074.0, 1023.0),
                1 => ulps(a.abs(), (r.next_u64() % 1_000_000) as i64),
                _ => a * log_uniform(&mut r, -62.0, 0.0),
            };
            check(a, b);
        }
        for _ in 0..count(2_000) {
            // k odd with 5k in [2^53, 2^54): 3k and 4k are doubles, 5k a midpoint.
            let k = ((r.next_u64() % (1 << 50)) | 1) as f64 + 1_801_439_850_948_198.0;
            let e = (r.next_u64() % 1800) as i32 - 900;
            let (a, b) = (dd::scale(3.0 * k, e), dd::scale(4.0 * k, e));
            check(a, b);
            check(dd::scale(3.0, e), dd::scale(4.0, e));
        }
    }

    /// `unit2` against the exact reference, bit for bit, component by component: random
    /// pairs over the exponent range (subnormals, the scaled path and the `2^-60` branch),
    /// pairs one ulp apart, Pythagorean pairs (exact units), lengths past `f64::MAX`, and
    /// tiny ratios whose quotient is a subnormal midpoint (the exact check).
    #[test]
    fn unit2_rounds_correctly() {
        let mut r = Rng::new(0x1607_2d17);
        let check = |a: f64, b: f64| {
            let (ux, uy) = unit2(a, b);
            for (c, got) in [(a, ux), (b, uy)] {
                let want = scx_testkit::mp::unit_component(c, a, b).unwrap();
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "unit2({a:e}, {b:e}) at {c:e}"
                );
            }
        };
        for i in 0..count(20_000) {
            let a = log_uniform(&mut r, -1074.0, 1023.0);
            let b = match i % 4 {
                0 => log_uniform(&mut r, -1074.0, 1023.0),
                1 => ulps(a.abs(), (r.next_u64() % 1_000) as i64),
                2 => a * log_uniform(&mut r, -70.0, 0.0),
                _ => log_uniform(&mut r, -3.0, 3.0),
            };
            check(a, b);
        }
        for (a, b) in [
            (3.0, 4.0),
            (-5.0, 12.0),
            (f64::MAX, f64::MAX),
            (-f64::MAX, f64::MAX / 3.0),
            (1.0, f64::MIN_POSITIVE),
            (5e-324, 5e-324),
            (5e-324, 0.0),
            (0.0, -7.0),
            // 3 2^-1074 / 2 = 1.5 2^-1074: a subnormal midpoint; the unit lies just below.
            (2.0, 3.0 * 5e-324),
            (-2.0, -5.0 * 5e-324),
            (4.0, 6.0 * 5e-324),
        ] {
            check(a, b);
            check(b, a);
        }
    }

    /// The long run (release): `FMATH_FAST_N` inputs and the hard cases.
    #[test]
    #[ignore = "long: run in release with FMATH_FAST_N and FMATH_HARD_DIR"]
    fn fast_path_changes_no_bit_long() {
        run(count(100_000_000));
    }
}
