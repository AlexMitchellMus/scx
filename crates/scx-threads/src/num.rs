// Written for solidcorex. Apache-2.0.
//! Exact rounding, as the threads database's scripts round, and the R40 series.
//!
//! A standard prints a limit to a fixed number of decimals, and a tie goes one way or the
//! other by the standard's convention. Each helper here reproduces one rounding by
//! construction: it works on the exact binary value of an `f64`, never on a product that
//! happens to land near a half.
//!
//! | Helper | Python expression it reproduces | Used for |
//! |---|---|---|
//! | [`py_round`] | `round(x, n)` on a float | millimetre columns |
//! | [`mm_as_written`] | `round(v * 25.4, 4)` | the millimetre columns of inch limits |
//! | [`r40_step`], [`r40_value`], [`r40_printed`] | `rule_iso965.r40_step` | the ISO 965-1 tolerances |
//!
//! It also holds the decimal exponent of a float from its text ([`decimal_exponent`]) and a
//! number as whole hundredths ([`hundredths`]). The later families' helpers (`Decimal`,
//! `Ratio`, `format_g`, the inch texts) join this module with the families that use them.
//!
//! Every function is total: a non-finite input, or one so large that the exact arithmetic
//! would overflow, gives `None`, never a panic. No floating logarithm or `pow` is used, so
//! every answer is the same on every platform, wasm included.

use core::cmp::Ordering;

/// The most decimals [`py_round`] takes.
pub const MAX_PLACES: u32 = 22;

/// Splits a finite `f64` into its sign, an integer mantissa below 2^53 and a power of two, so that
/// `x = ±mantissa * 2^exponent` exactly.
fn decompose(x: f64) -> (bool, u64, i32) {
    let bits = x.to_bits();
    let negative = bits >> 63 == 1;
    let biased = ((bits >> 52) & 0x7ff) as i32;
    let fraction = bits & ((1u64 << 52) - 1);
    if biased == 0 {
        (negative, fraction, -1074)
    } else {
        (negative, fraction | (1u64 << 52), biased - 1075)
    }
}

/// `10^n` as a `u128`, or `None` when it does not fit.
fn pow10(n: u32) -> Option<u128> {
    10u128.checked_pow(n)
}

/// `numerator / denominator` rounded to the nearest integer, a tie going to the even integer.
fn divide_half_even(numerator: u128, denominator: u128) -> Option<u128> {
    if denominator == 0 {
        return None;
    }
    let q = numerator.checked_div(denominator)?;
    let r = numerator.checked_rem(denominator)?;
    let twice = r.checked_mul(2)?;
    let up = match twice.cmp(&denominator) {
        Ordering::Greater => true,
        Ordering::Equal => q % 2 == 1,
        Ordering::Less => false,
    };
    if up { q.checked_add(1) } else { Some(q) }
}

/// `|x| * 10^n` rounded half to even on the exact binary value of `x`, for any `n` (negative divides).
/// `None` when the exact arithmetic would leave 128 bits.
fn scaled_half_even(x: f64, n: i32) -> Option<u128> {
    if !x.is_finite() {
        return None;
    }
    let (_, mantissa, exponent) = decompose(x);
    if mantissa == 0 {
        return Some(0);
    }
    let mut numerator = u128::from(mantissa);
    let mut denominator: u128 = 1;
    if n >= 0 {
        numerator = numerator.checked_mul(pow10(n.unsigned_abs())?)?;
    } else {
        denominator = denominator.checked_mul(pow10(n.unsigned_abs())?)?;
    }
    if exponent >= 0 {
        let shift = exponent.unsigned_abs();
        if shift >= 128 || numerator.leading_zeros() <= shift {
            return None;
        }
        numerator <<= shift;
    } else {
        let shift = exponent.unsigned_abs();
        if denominator.leading_zeros() < shift {
            // The divisor, denominator * 2^shift, is 2^128 or more, above every numerator: the quotient is below
            // one and rounds to one only above its half, denominator * 2^(shift - 1) (a tie goes to the even 0).
            // A half that leaves 128 bits is above every numerator too.
            let half = shift - 1;
            let above = denominator.leading_zeros() >= half && numerator > denominator << half;
            return Some(u128::from(above));
        }
        denominator <<= shift;
    }
    divide_half_even(numerator, denominator)
}

/// The decimal text of `±digits * 10^-places`, such as `-0.0016` for (true, 16, 4).
fn decimal_text(negative: bool, digits: u128, places: u32) -> String {
    let mut s = digits.to_string();
    let places = places as usize;
    if s.len() <= places {
        let pad = places + 1 - s.len();
        s = "0".repeat(pad) + &s;
    }
    let point = s.len() - places;
    let (whole, fraction) = s.split_at_checked(point).unwrap_or((s.as_str(), ""));
    let mut out = String::new();
    if negative {
        out.push('-');
    }
    out.push_str(whole);
    if places > 0 {
        out.push('.');
        out.push_str(fraction);
    }
    out
}

/// Python's `round(x, ndigits)` on a float.
///
/// Python rounds the exact binary value of `x` to `ndigits` decimals, a tie going to the even digit (a tie can
/// only happen when the binary value is exactly halfway, as 0.125 is), and returns the float nearest to that
/// decimal. This does the same: the rounding is done on the exact value with integers, and the decimal is turned
/// into the nearest `f64` by Rust's correctly rounded parser. `None` for a non-finite `x` (Python returns it
/// unchanged) or for `ndigits` above [`MAX_PLACES`].
#[must_use]
pub fn py_round(x: f64, ndigits: u32) -> Option<f64> {
    if !x.is_finite() || ndigits > MAX_PLACES {
        return None;
    }
    let (negative, _, exponent) = decompose(x);
    if exponent >= 0 {
        return Some(x); // already a whole number
    }
    let q = scaled_half_even(x, i32::try_from(ndigits).ok()?)?;
    decimal_text(negative, q, ndigits).parse::<f64>().ok()
}

/// The decimal exponent of the first significant digit of a positive finite `x`, from the shortest text that
/// reads back as `x` (Python's `repr`; Rust's `{:e}` writes the same digits). This is `floor(log10(x))` worked out
/// without a floating logarithm, so it is the same on every platform, wasm included. `None` for a value that is
/// not finite; for zero it is 0 and for a negative value the exponent of its magnitude, so a caller that needs a
/// positive value checks it first.
#[must_use]
pub fn decimal_exponent(x: f64) -> Option<i32> {
    if !x.is_finite() {
        return None;
    }
    let text = format!("{x:e}");
    let (_, e) = text.split_once('e')?;
    e.parse::<i32>().ok()
}

/// A length in inches in millimetres as the limits files write it: `round(v * 25.4, 4)` (see [`py_round`]).
#[must_use]
pub fn mm_as_written(inches: f64) -> Option<f64> {
    py_round(inches * 25.4, 4)
}

/// A number of millimetres as whole hundredths, when it is one within 1e-9 mm (as `build_limits.band_for` compares
/// a pitch and `metric::find_in` matches a size): 1.25 is 125, 0.7 is 70, 1.255 is `None`. `None` for a value that
/// is not finite and positive, or above a million millimetres, and for a value that is no whole hundredth above
/// zero (below 0.005 mm, which would otherwise match 0 within 1e-9 mm).
#[must_use]
pub fn hundredths(x: f64) -> Option<u32> {
    if !(x.is_finite() && x > 0.0 && x <= 1.0e6) {
        return None;
    }
    let u = (x * 100.0).round();
    // u is at most 1e8, so it fits a u32 exactly.
    let n = u as u32;
    (n > 0 && (f64::from(n) / 100.0 - x).abs() < 1e-9).then_some(n)
}

// ---------------------------------------------------------------------------------------------------------------
// The R40 series of preferred numbers (ISO 3)
// ---------------------------------------------------------------------------------------------------------------

/// The R40 series of ISO 3 from 100 to 950 (`rule_iso965.R40`; `rule_iso2903.R40` holds the same numbers as 1.00
/// to 9.50). Step k of the series is `R40[k mod 40]` times ten to the power `k div 40 - 2`, so step 0 is 1, step 40
/// is 10 and step 80 is 100.
pub const R40: [u16; 40] = [
    100, 106, 112, 118, 125, 132, 140, 150, 160, 170, 180, 190, 200, 212, 224, 236, 250, 265, 280,
    300, 315, 335, 355, 375, 400, 425, 450, 475, 500, 530, 560, 600, 630, 670, 710, 750, 800, 850,
    900, 950,
];

/// The two-digit form ISO 965-1's tables print below 100 micrometres for the R40 numbers whose third digit is not
/// zero (`rule_iso965.TWO_DIGIT`): 106 is printed 105 (10.5, 1.05), 236 is printed 240 (24), and so on.
pub const R40_TWO_DIGIT: [(u16, u16); 14] = [
    (106, 105),
    (112, 110),
    (118, 120),
    (132, 130),
    (212, 210),
    (224, 220),
    (236, 240),
    (265, 260),
    (315, 320),
    (335, 340),
    (355, 360),
    (375, 380),
    (425, 420),
    (475, 480),
];

/// `digits * 10^exponent` as the nearest `f64` (read from its decimal text, so it is exact where a float can be).
/// `None` where that is not a normal float above zero: an R40 number is never zero, and below about 2.2e-308 the
/// float could not tell neighbouring R40 numbers apart (the text `100e-53687093` reads as 0).
fn decimal_f64(digits: u16, exponent: i32) -> Option<f64> {
    format!("{digits}e{exponent}")
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_normal() && *v > 0.0)
}

/// The R40 step k as the `f64` nearest to its exact value (`rule_iso965.step_value`; the values of
/// `rule_iso2903.SERIES`, `round(v * 10 ** e, 4)`, are the same floats): step 0 is 1, step 80 is 100. `None` where
/// the value is not a normal float above zero (below about 2.2e-308 or above about 1.8e308).
#[must_use]
pub fn r40_value(step: i32) -> Option<f64> {
    let digits = *R40.get(usize::try_from(step.checked_rem_euclid(40)?).ok()?)?;
    decimal_f64(digits, step.checked_div_euclid(40)?.checked_sub(2)?)
}

/// The R40 step k as ISO 965-1's tables print it (`rule_iso965.printed`): the R40 number from 100 up, its two-digit
/// form ([`R40_TWO_DIGIT`]) below, so step 55 (23.6) is printed 24.
#[must_use]
pub fn r40_printed(step: i32) -> Option<f64> {
    let decade = step.checked_div_euclid(40)?;
    let digits = *R40.get(usize::try_from(step.checked_rem_euclid(40)?).ok()?)?;
    let shown = if decade >= 2 {
        digits
    } else {
        R40_TWO_DIGIT
            .iter()
            .find(|(a, _)| *a == digits)
            .map_or(digits, |(_, b)| *b)
    };
    decimal_f64(shown, decade.checked_sub(2)?)
}

/// Where [`r40_step`] puts a value that lies on the boundary between two R40 numbers.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum R40Tie {
    /// To the larger number (`rule_iso965.r40_step`: "a tie goes up"). The value is compared with the boundary
    /// itself: x >= sqrt(a b) goes up.
    Larger,
    /// To the smaller number (`rule_iso2903.r40_index`: Python's `min` keeps the first of two equal distances). The
    /// value's square is compared with the product: x x > a b goes up. The trapezoidal family
    /// takes it.
    Smaller,
}

/// The R40 step nearest to `x` by ratio: the step k whose value a satisfies sqrt(a' a) <= x < sqrt(a a''), a' and
/// a'' its neighbours, a value on a boundary going as `tie` says. `None` for a value that is not finite and
/// positive, and where a step of `x`'s decade or the next step is not a normal float above zero (from 1e308 up, and
/// below 1e-307).
///
/// The scripts compare `|log(a / x)|` with `|log(b / x)|`. Here the decade comes from the number's text
/// ([`decimal_exponent`]) and the comparison is made on the values without a logarithm, so the step is the same on
/// every platform. The two ways of [`R40Tie`] are the two scripts' comparisons, each as the family that uses it was
/// written; they can differ only for a value within a unit in the last place of a boundary, which no value of the
/// tables comes near (the trapezoidal test `rule_values_are_far_from_every_rounding_boundary` and the metric test of
/// the rule's margins show it).
///
/// The values are compared scaled by one power of two that brings `x` near 1. That moves no rounding of a product
/// or a root (the digits of a float do not depend on its exponent), but keeps the products of a far decade inside
/// the range of a float: 1.06e200 x 1.12e200 is infinite and 1.06e-200 x 1.12e-200 is zero, while the step of
/// 1.11e200 is the step of 1.11, 8000 steps on.
#[must_use]
pub fn r40_step(x: f64, tie: R40Tie) -> Option<i32> {
    if !(x.is_finite() && x > 0.0) {
        return None;
    }
    let e = decimal_exponent(x)?;
    let base = e.checked_mul(40)?;
    // The largest step of x's decade not above x; the decade's first step is 10^e, which is not above x.
    let mut k = base;
    for i in 1..40 {
        let step = base.checked_add(i)?;
        if r40_value(step)? <= x {
            k = step;
        }
    }
    let up = k.checked_add(1)?;
    let (a, b) = (r40_value(k)?, r40_value(up)?);
    // x is a normal float (a is one and not above it): 2^-(exponent + 52) brings it between 1 and 2, or between 2
    // and 4 at the top of the range, where that power would not be a normal float.
    let (_, _, exponent) = decompose(x);
    let s = pow2(exponent.checked_add(52)?.checked_neg()?.max(-1022))?;
    let (x, a, b) = (x * s, a * s, b * s);
    let goes_up = match tie {
        R40Tie::Larger => x >= (a * b).sqrt(),
        R40Tie::Smaller => x * x > a * b,
    };
    Some(if goes_up { up } else { k })
}

/// 2^n as an `f64` for the normal powers of two, n from -1022 to 1023, which a float holds exactly.
fn pow2(n: i32) -> Option<f64> {
    u64::try_from(n.checked_add(1023)?)
        .ok()
        .filter(|b| (1..=2046).contains(b))
        .map(|b| f64::from_bits(b << 52))
}

// ---------------------------------------------------------------------------------------------------------------
// Roundings and texts of the inch families
// ---------------------------------------------------------------------------------------------------------------

/// `numlib.half_up(x, places)`: `int(x * 10**places + 0.5 + 1e-9) / 10**places`.
///
/// The expression is evaluated in the same order with the same floats, `int()` is a truncation toward zero, and the
/// final division of two whole numbers is correctly rounded in both languages. A tie goes up for positive numbers,
/// and so does a scaled value within 1e-9 below the half, as in the script. `None` for a non-finite `x` or more than
/// [`MAX_PLACES`] places.
#[must_use]
pub fn half_up(x: f64, places: u32) -> Option<f64> {
    if !x.is_finite() || places > MAX_PLACES {
        return None;
    }
    let k = pow10_f64(places)?;
    let t = (x * k + 0.5 + 1e-9).trunc();
    if !t.is_finite() {
        return None;
    }
    // Python's int() has no negative zero: int(-0.4) is 0, and 0 / k is +0.0.
    if t == 0.0 {
        return Some(0.0);
    }
    Some(t / k)
}

/// `10^n` as an `f64`, exact up to `10^22`.
fn pow10_f64(n: u32) -> Option<f64> {
    const P: [f64; 23] = [
        1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16,
        1e17, 1e18, 1e19, 1e20, 1e21, 1e22,
    ];
    P.get(usize::try_from(n).ok()?).copied()
}

/// `numlib.r4(x)`: four decimals, a tie going up ([`half_up`]).
#[must_use]
pub fn r4(x: f64) -> Option<f64> {
    half_up(x, 4)
}

/// `numlib.half_even(x, places)`:
/// `float(Decimal(repr(round(x, 10))).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_EVEN))`: the float
/// is rounded to ten places ([`py_round`]), taken as the decimal its shortest text gives, and that decimal rounded
/// to `places` with a tie going to the even digit. `None` for a non-finite `x`, or one too large for the exact
/// arithmetic.
#[must_use]
pub fn half_even(x: f64, places: u32) -> Option<f64> {
    let y = py_round(x, 10)?;
    // The shortest text that reads back as `y` (Python's repr): digits and a decimal exponent.
    let text = format!("{:e}", y.abs());
    let (mantissa, exponent) = text.split_once('e')?;
    let digits: String = mantissa.chars().filter(char::is_ascii_digit).collect();
    let value: u128 = digits.parse().ok()?;
    // |y| = value * 10^(exponent - (len - 1)); scaled to `places` it is value * 10^shift.
    let shift = i64::from(exponent.parse::<i32>().ok()?) - i64::try_from(digits.len() - 1).ok()?
        + i64::from(places);
    let q = if shift >= 0 {
        value.checked_mul(pow10(u32::try_from(shift).ok()?)?)?
    } else if shift < -38 {
        0
    } else {
        divide_half_even(value, pow10(u32::try_from(-shift).ok()?)?)?
    };
    // Python's context holds 28 digits: a quotient of more raises InvalidOperation.
    if q >= pow10(28)? {
        return None;
    }
    decimal_text(y.is_sign_negative(), q, places)
        .parse::<f64>()
        .ok()
}

const SIXTEENTH: u32 = 625;

fn gcd_u32(a: u32, b: u32) -> u32 {
    let (mut a, mut b) = (a, b);
    // At most about 50 steps for 32-bit numbers.
    for _ in 0..64 {
        // `None` once b is 0, when a is the greatest common divisor.
        let Some(r) = a.checked_rem(b) else { break };
        (a, b) = (b, r);
    }
    a
}

/// A size of a whole number of sixteenths of an inch as a fraction in lowest terms: `1/4`, `5`, and a whole number
/// with a fraction written with `separator` between them (`1 1/8` with `" "`, `1-1/8` with `"-"`), as the families'
/// designations write it. `None` for a size (in ten-thousandths of an inch) that is not a whole number of
/// sixteenths.
#[must_use]
pub fn inch_fraction_label(ten_thousandths: u32, separator: &str) -> Option<String> {
    if !ten_thousandths.is_multiple_of(SIXTEENTH) {
        return None;
    }
    let s = ten_thousandths / SIXTEENTH;
    let (whole, rest) = (s / 16, s % 16);
    if rest == 0 {
        return Some(whole.to_string());
    }
    let g = gcd_u32(rest, 16).max(1);
    let frac = format!("{}/{}", rest.checked_div(g)?, 16u32.checked_div(g)?);
    Some(if whole == 0 {
        frac
    } else {
        format!("{whole}{separator}{frac}")
    })
}

/// A size in ten-thousandths of an inch as a decimal: `3.590` when `places` is 3 and the fourth place is zero, four
/// places otherwise (`0.5313`, and `3.5900` when `places` is 4).
#[must_use]
pub fn inch_decimal_label(ten_thousandths: u32, places: u32) -> String {
    let whole = ten_thousandths / 10000;
    let rest = ten_thousandths % 10000;
    if places == 3 && rest.is_multiple_of(10) {
        format!("{whole}.{:03}", rest / 10)
    } else {
        format!("{whole}.{rest:04}")
    }
}

/// A whole number and a proper fraction (`1-1/8`, `1 1/8`, `1/2`, spaces around the parts allowed) in units of
/// 1/`scale`, when it is a whole number of them: `parse_fraction("1 1/8", 10000)` is 11250 and
/// `parse_fraction("2 1/2", 4)` is 10. `None` for anything else: no fraction, a zero or improper fraction (`0/4`,
/// `5/4`), a value that is not a whole number of units (`1/3` in ten-thousandths) or that leaves a `u32`, and a zero
/// scale. A fraction in higher terms reads as its value (`1250000/5000000` as `1/4`).
#[must_use]
pub fn parse_fraction(text: &str, scale: u32) -> Option<u32> {
    if scale == 0 {
        return None;
    }
    let (num, den) = text.split_once('/')?;
    let (whole, num) = match num.trim().rsplit_once([' ', '-']) {
        Some((w, n)) => (w.trim().parse::<u32>().ok()?, n),
        None => (0, num),
    };
    let num: u32 = num.trim().parse().ok()?;
    let den: u32 = den.trim().parse().ok()?;
    if den == 0 || num == 0 || num >= den {
        return None;
    }
    // In 64 bits, which hold the product of two `u32`: the part is below the scale, as the fraction is below one.
    let part = u64::from(num).checked_mul(u64::from(scale))?;
    let den = u64::from(den);
    if part.checked_rem(den)? != 0 {
        return None;
    }
    whole
        .checked_mul(scale)?
        .checked_add(u32::try_from(part.checked_div(den)?).ok()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn py_round_takes_the_exact_binary_value() {
        // 2.675 is 2.67499999999999982236431605997495353221893310546875 in binary: Python
        // gives 2.67.
        assert_eq!(py_round(2.675, 2), Some(2.67));
        // 0.125 and 0.375 are exact halves: the tie goes to the even digit.
        assert_eq!(py_round(0.125, 2), Some(0.12));
        assert_eq!(py_round(0.375, 2), Some(0.38));
        assert_eq!(py_round(2.5, 0), Some(2.0));
        assert_eq!(py_round(-0.125, 2), Some(-0.12));
        // 25.4 x 0.073 is 1.8541999999999998 in floating point; four places give 1.8542.
        assert_eq!(py_round(0.073 * 25.4, 4), Some(1.8542));
        assert_eq!(py_round(1e300, 4), Some(1e300));
        assert_eq!(py_round(f64::NAN, 4), None);
        assert_eq!(py_round(f64::INFINITY, 4), None);
        assert_eq!(py_round(1.0, 99), None);
        assert_eq!(py_round(5e-324, 4), Some(0.0));
    }

    #[test]
    fn mm_as_written_rounds_the_product() {
        assert_eq!(mm_as_written(0.6234), Some(15.8344));
        assert_eq!(mm_as_written(0.073), Some(1.8542));
        assert_eq!(mm_as_written(f64::NAN), None);
    }

    #[test]
    fn r40_steps_round_by_ratio() {
        assert_eq!(r40_value(80), Some(100.0));
        assert_eq!(r40_value(0), Some(1.0));
        assert_eq!(r40_printed(80 - 40 + 15), Some(24.0)); // 23.6 printed as 24
        assert_eq!(r40_printed(80 + 15), Some(236.0));
        // 102.96 is the boundary between 100 and 106.
        assert_eq!(r40_step(102.95, R40Tie::Larger), Some(80));
        assert_eq!(r40_step(102.97, R40Tie::Larger), Some(81));
        assert_eq!(r40_step(100.0, R40Tie::Larger), Some(80));
        assert_eq!(r40_step(97.5, R40Tie::Larger), Some(80)); // sqrt(95 * 100) = 97.47
        assert_eq!(r40_step(97.4, R40Tie::Larger), Some(79));
        assert_eq!(r40_step(f64::NAN, R40Tie::Larger), None);
        assert_eq!(r40_step(0.0, R40Tie::Larger), None);
        // 1.03 squared is 1.0609, above 1 x 1.06: the larger; 1.029 the smaller.
        assert_eq!(r40_step(1.03, R40Tie::Smaller), Some(1));
        assert_eq!(r40_step(1.029, R40Tie::Smaller), Some(0));
        assert_eq!(r40_step(116.0, R40Tie::Smaller), Some(83));
        assert_eq!(r40_step(-1.0, R40Tie::Smaller), None);
        assert_eq!(r40_step(f64::INFINITY, R40Tie::Smaller), None);
        assert_eq!(r40_step(f64::MAX, R40Tie::Larger), None);
        // The series 1, 1.06, ... 9500 of `rule_iso2903.SERIES` is the floats nearest to the
        // decimals.
        for i in 0..200 {
            let hundredths = u64::from(R40[i % 40]) * 10u64.pow((i / 40) as u32);
            assert_eq!(r40_value(i as i32), Some(hundredths as f64 / 100.0), "{i}");
        }
    }

    #[test]
    fn decimal_exponent_is_read_from_the_text() {
        assert_eq!(decimal_exponent(1.0), Some(0));
        assert_eq!(decimal_exponent(999.9999999999999), Some(2));
        assert_eq!(decimal_exponent(1000.0), Some(3));
        assert_eq!(decimal_exponent(0.0046), Some(-3));
        assert_eq!(decimal_exponent(5e-324), Some(-324));
        assert_eq!(decimal_exponent(f64::NAN), None);
        assert_eq!(decimal_exponent(f64::NEG_INFINITY), None);
    }

    #[test]
    fn exact_hundredths() {
        assert_eq!(hundredths(1.25), Some(125));
        assert_eq!(hundredths(0.7), Some(70));
        assert_eq!(hundredths(1.255), None);
        assert_eq!(hundredths(0.0), None);
        assert_eq!(hundredths(-1.0), None);
        assert_eq!(hundredths(1e7), None);
        assert_eq!(hundredths(f64::NAN), None);
    }

    #[test]
    fn shared_helpers_take_hostile_input() {
        let numbers = [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            0.0,
            -0.0,
            -1.0,
            f64::MIN_POSITIVE,
            5e-324,
            1e-300,
            0.5,
            1.0,
            9_007_199_254_740_993.0,
            1e300,
            f64::MAX,
            f64::MIN,
        ];
        for x in numbers {
            let _ = decimal_exponent(x);
            let _ = hundredths(x);
            assert!(py_round(x, 4).is_none_or(f64::is_finite));
            for tie in [R40Tie::Larger, R40Tie::Smaller] {
                if let Some(k) = r40_step(x, tie) {
                    assert!(r40_value(k).is_some_and(f64::is_finite), "{x:e}");
                }
            }
        }
        for k in [i32::MIN, -100_000, -1, 0, 1, 80, 100_000, i32::MAX] {
            assert!(r40_value(k).is_none_or(f64::is_finite));
            assert!(r40_printed(k).is_none_or(f64::is_finite));
        }
    }

    #[test]
    fn py_round_at_its_edges() {
        assert_eq!(py_round(4503599627370497.0, 2), Some(4503599627370497.0));
        assert_eq!(py_round(1e22, 22), Some(1e22));
        assert_eq!(py_round(3e-23, 22), Some(0.0));
        assert_eq!(py_round(-3e-23, 22), Some(-0.0));
        assert_eq!(py_round(6e-23, 22), Some(1e-22));
        assert_eq!(py_round(1e-30, 22), Some(0.0));
        // Its binary value lies below the half, as Python gives.
        assert_eq!(py_round(1.5e-22, 22), Some(1e-22));
        assert_eq!(py_round(5.1e-23, 22), Some(1e-22));
        assert_eq!(py_round(-5.1e-23, 22), Some(-1e-22));
        assert_eq!(py_round(2.6e-23, 22), Some(0.0));
        assert_eq!(py_round(-2.6e-23, 22), Some(-0.0));
    }

    /// Far from 1 the products of neighbouring R40 numbers leave the range of a float; the
    /// step is still the step of the same digits near 1, up to the ends of the range.
    #[test]
    fn r40_steps_far_from_one() {
        for tie in [R40Tie::Larger, R40Tie::Smaller] {
            assert_eq!(r40_step(1.11, tie), Some(2));
            assert_eq!(r40_step(1.06e200, tie), Some(8001));
            assert_eq!(r40_step(1.11e200, tie), Some(8002));
            assert_eq!(r40_step(1.06e-200, tie), Some(-7999));
            assert_eq!(r40_step(1.11e-200, tie), Some(-7998));
            assert_eq!(r40_step(9.9e307, tie), Some(12320));
            assert_eq!(r40_step(1.03e-307, tie), Some(-12279));
            assert_eq!(r40_step(1e-307, tie), Some(-12280));
            assert_eq!(r40_step(1e308, tie), None);
            assert_eq!(r40_step(9.99e-308, tie), None);
        }
    }

    #[test]
    fn half_up_is_the_numlib_expression() {
        assert_eq!(r4(0.12345), Some(0.1235));
        assert_eq!(r4(0.21875), Some(0.2188));
        // 1e-9 is added after scaling: a value 1e-9 of a unit below the half does not reach it
        assert_eq!(r4(0.123449999), Some(0.1234));
        // the float 0.3 * 0.0055 times 10000 is 16.499999999999996; the added 1e-9 takes it up
        assert_eq!(r4(0.3 * 0.0055), Some(0.0017));
        assert_eq!(r4(0.12344), Some(0.1234));
        assert_eq!(half_up(f64::NAN, 4), None);
        assert_eq!(half_up(1.0, 40), None);
        assert_eq!(half_up(1e300, 22), None);
        assert_eq!(half_up(1.0, 23), None);
    }

    #[test]
    fn half_even_is_the_numlib_expression() {
        assert_eq!(half_even(0.21875, 4), Some(0.2188));
        assert_eq!(half_even(0.23125, 4), Some(0.2312));
        assert_eq!(half_even(f64::INFINITY, 4), None);
        // 0.3 * 0.0055 is 0.0016499999999999998; at ten places it is the decimal 0.00165, a tie: even gives 0.0016.
        assert_eq!(half_even(0.3 * 0.0055, 4), Some(0.0016));
        // 0.00485 is a tie at four places: even gives 0.0048; 0.00495 gives 0.005.
        assert_eq!(half_even(0.00485, 4), Some(0.0048));
        assert_eq!(half_even(0.00495, 4), Some(0.005));
        assert_eq!(half_even(-0.00485, 4), Some(-0.0048));
        // Python's 28 digits: a result of more raises InvalidOperation.
        assert_eq!(half_even(1e26, 3), None);
        assert!(half_even(1e24, 3).is_some());
    }

    #[test]
    fn the_sign_of_zero_is_pythons() {
        // int(-1.5 + 0.5 + 1e-9) / 1 is 0 / 1, which is +0.0 in Python.
        let z = half_up(-1.5, 0).unwrap();
        assert!(z == 0.0 && z.is_sign_positive());
        let z = half_up(-0.125, 1).unwrap();
        assert!(z == 0.0 && z.is_sign_positive());
        assert_eq!(half_up(-1.56, 1), Some(-1.5));
        // Decimal('-0.5').quantize(Decimal(1), rounding=ROUND_HALF_EVEN) is Decimal('-0'): float -0.0.
        for (x, n) in [(-0.5, 0), (-0.125, 0), (-0.0, 2), (-1e-5, 2)] {
            let z = half_even(x, n).unwrap();
            assert!(z == 0.0 && z.is_sign_negative(), "{x} {n}");
        }
    }

    /// Every power of ten of `half_up`'s table: 0.6 units of the last place rounds up to one unit, at every place
    /// from 0 to 22, so a wrong power at any place moves the result.
    #[test]
    fn half_up_at_every_place() {
        for n in 0..=22u32 {
            let x: f64 = format!("6e-{}", n + 1).parse().unwrap();
            let one: f64 = format!("1e-{n}").parse().unwrap();
            assert_eq!(half_up(x, n), Some(one), "{n}");
            assert_eq!(half_up(0.4 * one, n), Some(0.0), "{n}");
        }
    }

    #[test]
    fn inch_texts() {
        assert_eq!(inch_fraction_label(11250, " ").as_deref(), Some("1 1/8"));
        assert_eq!(inch_fraction_label(11250, "-").as_deref(), Some("1-1/8"));
        assert_eq!(inch_fraction_label(2500, " ").as_deref(), Some("1/4"));
        assert_eq!(inch_fraction_label(50000, " ").as_deref(), Some("5"));
        assert_eq!(inch_fraction_label(35900, " "), None);
        assert_eq!(inch_decimal_label(35900, 3), "3.590");
        assert_eq!(inch_decimal_label(5313, 3), "0.5313");
        assert_eq!(inch_decimal_label(35900, 4), "3.5900");
        assert_eq!(parse_fraction("1 1/8", 10000), Some(11250));
        assert_eq!(parse_fraction("1-1/8", 10000), Some(11250));
        assert_eq!(parse_fraction("2 1/2", 4), Some(10));
        assert_eq!(parse_fraction("1250000/5000000", 10000), Some(2500));
        assert_eq!(parse_fraction("1/3", 10000), None);
        assert_eq!(parse_fraction("0/4", 4), None);
        assert_eq!(parse_fraction("5/4", 4), None);
        assert_eq!(parse_fraction("1/2", 0), None);
        assert_eq!(parse_fraction("99999999999/2", u32::MAX), None);
    }
}
