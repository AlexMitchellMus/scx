// Moved from solidcore `solidcore/crates/solidcore/src/blend/fillet_section/interval.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Fork: `sm_Ivl` and its helpers in
// `source/SMLib/src/SmFilletSection.cpp` (tangency-labs/smlib@11ea2d9); see [`super`] for the
// table. Deviations: the widening and the products whose result is subnormal are computed in
// integers where the floating operation would be subnormal, bit for bit the same values (an
// Intel core's microcode assist on every subnormal result made them 17 to 25 times slower;
// [`round_up`], `product`).
// Changes: `cmin` and `cmax` public (callers above use them); `next_up` from `crate::certified`
// and `sqrt` from `crate::vector3d`; paths. Results unchanged bit for bit.
//! Rounded interval arithmetic for the G^n section's certificate: every result widened
//! outward past its rounding error, so it holds the exact result of the operation on any
//! numbers in the operands. An empty or undefined result (a division by an interval holding
//! 0, a NaN) is the whole line, which no test passes.
//!
//! Fork: `sm_Ivl` and its helpers in `source/SMLib/src/SmFilletSection.cpp`
//! (tangency-labs/smlib@11ea2d9); see [`super`] for the table.
//!
//! Deviations: the widening and the products whose result is subnormal are computed
//! without a subnormal operation (the widening in floating point scaled into the normal
//! range, the products in integers), bit for bit the same values (an Intel core's microcode
//! assist on every subnormal result made them 17 to 25 times slower; [`round_up`],
//! `product`).

use core::ops::{Add, Div, Mul, Sub};

/// `std::min(a, b)`: `(b < a) ? b : a` (a NaN `a` is kept).
#[inline]
pub fn cmin(a: f64, b: f64) -> f64 {
    if b < a { b } else { a }
}

/// `std::max(a, b)`: `(a < b) ? b : a` (a NaN `a` is kept).
#[inline]
pub fn cmax(a: f64, b: f64) -> f64 {
    if a < b { b } else { a }
}

/// `sm_Dn`: moved down by twice the rounding error of an operation that gave `x`
/// (`|x| 2^-53`, or `2^-1075` below the normal range).
#[inline]
#[must_use]
pub fn round_down(x: f64) -> f64 {
    x - widening(x)
}

/// `sm_Up`: moved up by twice the rounding error of an operation that gave `x`.
#[inline]
#[must_use]
pub fn round_up(x: f64) -> f64 {
    x + widening(x)
}

/// The relative part of [`widening`].
const WIDEN_REL: f64 = 2.3e-16;
/// The absolute part of [`widening`].
const WIDEN_ABS: f64 = 1.0e-300;
/// Below this, `|x| WIDEN_REL` is under the normal range (`9e-293 * 2.3e-16 = 2.07e-308`,
/// less than `f64::MIN_POSITIVE`, 2.2250738585072014e-308).
const WIDEN_TINY: f64 = 9.0e-293;

/// `|x| * 2.3e-16 + 1.0e-300`, bit for bit, the amount [`round_down`] and [`round_up`]
/// move `x` by (not the fork's, which writes the expression; the value is the same).
///
/// For `0 < |x| <` [`WIDEN_TINY`] (every end of an interval that holds 0 is about 1e-300
/// from it) the product `|x| * 2.3e-16` is subnormal, and an Intel core takes a microcode
/// assist for every subnormal result: 28 ns against 1.6 ns for a normal one, which was
/// most of a G^n certificate's time. There it is computed in integers as the floating
/// operations round it: the product rounded once to the subnormal grid (`2^-1074`, ties
/// to even), then the sum with 1e-300 rounded to 1e-300's grid (ties to an even
/// significand). Every other `x` (0, a normal product, infinities, NaN) takes the
/// expression itself.
///
/// Those two roundings are done in floating point scaled into the normal range
/// ([`widening_scaled`]), which inlines to a few operations; the integer form
/// ([`widening_tiny`]) is kept for the rare product the scaled one cannot round alone.
#[inline]
fn widening(x: f64) -> f64 {
    let a = x.abs();
    if a > 0.0 && a < WIDEN_TINY {
        if let Some(w) = widening_scaled(a) {
            return w;
        }
        if let Some(w) = widening_tiny(a) {
            return w;
        }
    }
    a * WIDEN_REL + WIDEN_ABS
}

/// `2^600`, exact.
const TWO_600: f64 = f64::from_bits((1023 + 600) << 52);
/// `2^-474`, exact.
const TWO_M474: f64 = f64::from_bits((1023 - 474) << 52);
/// `2^-600`, exact.
const TWO_M600: f64 = f64::from_bits((1023 - 600) << 52);
/// [`WIDEN_REL`] `2^474`, exact (a power-of-two scaling of a normal number).
const WIDEN_REL_S: f64 = WIDEN_REL * f64::from_bits((1023 + 474) << 52);
/// [`WIDEN_ABS`] `2^600`, exact.
const WIDEN_ABS_S: f64 = WIDEN_ABS * TWO_600;
/// `2^52`: adding it rounds a number in `[0, 2^52)` to an integer, ties to even.
const TWO_52: f64 = f64::from_bits((1023 + 52) << 52);

/// [`widening`] for a positive `a` under [`WIDEN_TINY`], in floating point scaled by
/// `2^1074` and `2^600` so that nothing is subnormal; `None` where the product lands on a
/// half-integer of the subnormal grid, which this form cannot round alone. That is rare
/// where the ends are hot (0.06-0.3% of the tiny ends in the slowest tests) and common only
/// near [`WIDEN_TINY`], where the product's own grid is half a unit.
///
/// Bit for bit the expression where it answers:
/// - `p = (a 2^600) (WIDEN_REL 2^474)` is `a WIDEN_REL` in units of `2^-1074`, rounded to 53
///   bits: both scalings are exact (`a 2^600 >= 2^-474`, normal), and the product is normal
///   and under `WIDEN_TINY WIDEN_REL 2^1074 = 4.2e15 < 2^52`.
/// - `n = (p + 2^52) - 2^52` is `p` rounded to an integer, ties to even. Rounding is monotone
///   and every half-integer under `2^52` is a double, so the exact product and `p` round to
///   the same integer unless `p` is a half-integer: that case is refused. `n` is then the
///   subnormal product `a * WIDEN_REL` in units of `2^-1074`.
/// - `(WIDEN_ABS 2^600 + n 2^-474) 2^-600` is that product plus `WIDEN_ABS`, rounded once:
///   the sum scaled by `2^600` with both terms normal or 0 (rounding commutes with a power-
///   of-two scaling while nothing is subnormal), scaled back exactly (the sum is normal).
#[inline]
fn widening_scaled(a: f64) -> Option<f64> {
    let p = (a * TWO_600) * WIDEN_REL_S;
    let n = (p + TWO_52) - TWO_52;
    if (p - n).abs() == 0.5 {
        return None;
    }
    Some((WIDEN_ABS_S + n * TWO_M474) * TWO_M600)
}

/// The integer significand and the exponent of a positive finite `x`:
/// `x = m 2^(e - 1075)` (a subnormal `x` has no hidden bit and `e = 1`).
fn significand_exponent(x: f64) -> (u64, u64) {
    let bits = x.to_bits();
    let e = (bits >> 52) & 0x7ff;
    let f = bits & ((1 << 52) - 1);
    if e == 0 { (f, 1) } else { (f | (1 << 52), e) }
}

/// `a * b`, bit for bit (not the fork's, which writes the product). Where the product is
/// subnormal, an Intel core takes a microcode assist (41 ns against 2 ns; a G^n
/// certificate meets one wherever an end about 1e-300 from 0 meets a number under about
/// 2e-8): there it is the product of the significands in integers, rounded once to the
/// subnormal grid `2^-1074` (ties to even). Every other product is the floating one.
#[inline]
fn product(a: f64, b: f64) -> f64 {
    let (ba, bb) = (a.to_bits(), b.to_bits());
    let (ea, eb) = ((ba >> 52) & 0x7ff, (bb >> 52) & 0x7ff);
    // |a b| < 2^(ea + eb - 2044): under 2^-1075 (rounds to 0, no assist) for ea + eb <= 969;
    // at least 2^-1022 (normal) for ea + eb >= 1024, which takes in every infinity or NaN
    // (e = 0x7ff); one range test lets nearly every product through, and subnormal inputs
    // (e = 0) inside the range take the floating product too
    if !(970..1024).contains(&(ea + eb)) || ea == 0 || eb == 0 {
        return a * b;
    }
    product_subnormal(a, b).unwrap_or(a * b)
}

/// [`product`] in integers, for normal `a`, `b` with `969 < ea + eb < 1024`; `None` where
/// the product is not under the normal range after all.
#[cold]
#[inline(never)]
fn product_subnormal(a: f64, b: f64) -> Option<f64> {
    let (ma, ea) = significand_exponent(a.abs());
    let (mb, eb) = significand_exponent(b.abs());
    // |a b| = ma mb 2^(ea + eb - 2150): in units of 2^-1074, ma mb 2^(ea + eb - 1076)
    let sh = 1076_u64.checked_sub(ea + eb)?;
    if !(1..128).contains(&sh) {
        return None;
    }
    let p = u128::from(ma) * u128::from(mb);
    if (p >> sh) >= 1 << 52 {
        return None; // normal
    }
    let n = u64::try_from(shift_rounded(p, sh, |q| q & 1 == 1)).ok()?;
    let sign = (a.to_bits() ^ b.to_bits()) & (1 << 63);
    Some(f64::from_bits(sign | n))
}

/// `q >> sh` rounded to nearest, a tie to the side `odd` does not call odd.
fn shift_rounded(q: u128, sh: u64, odd: impl Fn(u128) -> bool) -> u128 {
    let lo = q >> sh;
    let rest = q & ((1 << sh) - 1);
    let half = 1 << (sh - 1);
    if rest > half || (rest == half && odd(lo)) {
        lo + 1
    } else {
        lo
    }
}

/// [`widening`] for a positive finite `a` under [`WIDEN_TINY`], in integers; `None` where the
/// exponents leave the cases worked out (never for these constants). Reached only where
/// [`widening_scaled`] refuses a tie.
#[cold]
#[inline(never)]
fn widening_tiny(a: f64) -> Option<f64> {
    let (ma, ea) = significand_exponent(a);
    let (mc, ec) = significand_exponent(WIDEN_REL);
    let (mf, ef) = significand_exponent(WIDEN_ABS);
    // a * WIDEN_REL = ma mc 2^(ea + ec - 2150), in units of the subnormal grid 2^-1074:
    // ma mc 2^(ea + ec - 1076), rounded once (ties to even)
    let sh = 1076_u64.checked_sub(ea + ec)?;
    if !(1..128).contains(&sh) {
        return None;
    }
    let n = shift_rounded(u128::from(ma) * u128::from(mc), sh, |q| q & 1 == 1);
    // t = n 2^-1074; WIDEN_ABS = mf 2^(ef - 1075), its grid 2^(ef - 1075): t is n 2^(1 - ef)
    // of those, and the sum mf + that is rounded to an integer (ties to an even
    // significand), staying in WIDEN_ABS's binade
    let sh2 = ef.checked_sub(1)?;
    if !(1..64).contains(&sh2) {
        return None;
    }
    let mf = u128::from(mf);
    if (n >> sh2) + mf >= 1 << 53 {
        return None;
    }
    let k = shift_rounded(n, sh2, |q| (mf + q) & 1 == 1);
    let k = u64::try_from(k).ok()?;
    Some(f64::from_bits(WIDEN_ABS.to_bits() + k))
}

/// `sm_Ivl`: the closed interval `[lo, hi]`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Ivl {
    /// The lower end.
    pub lo: f64,
    /// The upper end.
    pub hi: f64,
}

impl From<f64> for Ivl {
    /// `sm_Ivl(double d)`: the point interval `[d, d]`.
    #[inline]
    fn from(d: f64) -> Self {
        Self { lo: d, hi: d }
    }
}

impl Ivl {
    /// `sm_Ivl(double a, double b)`.
    #[must_use]
    pub const fn new(lo: f64, hi: f64) -> Self {
        Self { lo, hi }
    }

    /// `sm_Whole`: the whole line.
    #[must_use]
    pub const fn whole() -> Self {
        Self::new(f64::NEG_INFINITY, f64::INFINITY)
    }

    /// `sm_Checked`: `[a, b]` rounded outward, or the whole line if either is NaN.
    #[must_use]
    #[inline]
    pub fn checked(a: f64, b: f64) -> Self {
        if a.is_nan() || b.is_nan() {
            Self::whole()
        } else {
            Self::new(round_down(a), round_up(b))
        }
    }

    /// `sm_Positive(const sm_Ivl &)`: every number in it is positive.
    #[must_use]
    pub fn is_positive(self) -> bool {
        self.lo > 0.0
    }

    /// `sm_Sqrt(const sm_Ivl &)`: the square roots of its non-negative part (the whole line
    /// if it has none).
    #[must_use]
    pub fn sqrt(self) -> Self {
        // !(x.hi >= 0.0): a NaN end fails it too
        let has_non_negative = self.hi >= 0.0;
        if !has_non_negative {
            return Self::whole();
        }
        Self::checked(
            crate::vector3d::sqrt(cmax(self.lo, 0.0)),
            crate::vector3d::sqrt(self.hi),
        )
    }

    /// `sm_Mag`: the largest magnitude in it.
    #[must_use]
    pub fn mag(self) -> f64 {
        cmax(self.lo.abs(), self.hi.abs())
    }

    /// `sm_Mig`: the least magnitude in it, 0 where it holds 0.
    #[must_use]
    pub fn mig(self) -> f64 {
        if self.lo > 0.0 {
            self.lo
        } else if self.hi < 0.0 {
            -self.hi
        } else {
            0.0
        }
    }

    /// `sm_Mid`: its middle.
    #[must_use]
    pub fn mid(self) -> f64 {
        0.5 * (self.lo + self.hi)
    }

    /// `sm_Hull`: the smallest interval holding both.
    #[must_use]
    pub fn hull(self, b: Self) -> Self {
        Self::new(cmin(self.lo, b.lo), cmax(self.hi, b.hi))
    }

    /// Both ends are finite and in order.
    #[must_use]
    pub fn is_finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }

    /// `[lo, hi]` moved outward by one ulp at each end, or the whole line unless both
    /// ends are finite and in order.
    ///
    /// Soundness: one ulp outward covers round-to-nearest for + - * /. A correctly
    /// rounded operation returns the double nearest its exact result, so the exact
    /// result lies between that double's neighbours (an overflow past the largest
    /// double moves the end to infinity, and the result is the whole line).
    ///
    /// This is the tighter sibling of [`Ivl::checked`], whose relative `2.3e-16 |x|`
    /// step can reach two ulps and widens exact zeros by `1e-300`. Proofs that must
    /// close at an exactly attained bound use the `*_ulp` operations built on it.
    #[must_use]
    pub fn outward_ulp(lo: f64, hi: f64) -> Self {
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Self::new(-(-lo).next_up(), hi.next_up())
        } else {
            Self::whole()
        }
    }

    /// `self + b` rounded one ulp outward ([`Ivl::outward_ulp`]). Adding an exact 0 is
    /// exact in IEEE arithmetic and is returned unwidened. Not finite: the whole line.
    #[must_use]
    pub fn add_ulp(self, b: Self) -> Self {
        if !self.is_finite() || !b.is_finite() {
            Self::whole()
        } else if self == Self::from(0.0) {
            b
        } else if b == Self::from(0.0) {
            self
        } else {
            Self::outward_ulp(self.lo + b.lo, self.hi + b.hi)
        }
    }

    /// `self - b` rounded one ulp outward. Subtracting an exact 0 is exact, and a point
    /// interval `[x, x]` holds only the double `x`, so `[x, x] - [x, x]` is exactly 0
    /// (IEEE `x - x == 0` for finite `x`). Not finite: the whole line.
    #[must_use]
    pub fn sub_ulp(self, b: Self) -> Self {
        if !self.is_finite() || !b.is_finite() {
            Self::whole()
        } else if self.lo == self.hi && self == b {
            Self::from(0.0)
        } else if b == Self::from(0.0) {
            self
        } else {
            Self::outward_ulp(self.lo - b.hi, self.hi - b.lo)
        }
    }

    /// `self * b` rounded one ulp outward. A product with an exact 0 or 1 is exact and
    /// is returned unwidened. Not finite: the whole line.
    #[must_use]
    pub fn mul_ulp(self, b: Self) -> Self {
        if !self.is_finite() || !b.is_finite() {
            return Self::whole();
        }
        if self == Self::from(0.0) || b == Self::from(0.0) {
            return Self::from(0.0);
        }
        if self == Self::from(1.0) {
            return b;
        }
        if b == Self::from(1.0) {
            return self;
        }
        // Finite operands: a product overflows to infinity but is never NaN.
        let products = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        Self::outward_ulp(
            products.into_iter().fold(f64::INFINITY, f64::min),
            products.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }

    /// `self / b` rounded one ulp outward, for a divisor that excludes 0 (otherwise the
    /// whole line). Dividing by an exact 1, dividing an exact 0, and `[x, x] / [x, x]`
    /// are exact and are returned unwidened. Not finite: the whole line.
    #[must_use]
    pub fn div_ulp(self, b: Self) -> Self {
        let excludes_zero = b.lo > 0.0 || b.hi < 0.0;
        if !self.is_finite() || !b.is_finite() || !excludes_zero {
            return Self::whole();
        }
        if self == Self::from(0.0) || b == Self::from(1.0) {
            return self;
        }
        if self.lo == self.hi && self == b {
            return Self::from(1.0);
        }
        let quotients = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        Self::outward_ulp(
            quotients.into_iter().fold(f64::INFINITY, f64::min),
            quotients.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
}

impl Add for Ivl {
    type Output = Self;
    #[inline]
    fn add(self, b: Self) -> Self {
        Self::checked(self.lo + b.lo, self.hi + b.hi)
    }
}

impl Sub for Ivl {
    type Output = Self;
    #[inline]
    fn sub(self, b: Self) -> Self {
        Self::checked(self.lo - b.hi, self.hi - b.lo)
    }
}

impl Mul for Ivl {
    type Output = Self;
    #[inline]
    fn mul(self, b: Self) -> Self {
        // A point factor (an exact net coordinate, a weight): the four products are two,
        // each twice. The min and max, the NaN test and the signed zeros come out as the four
        // give them, bit for bit (`point_times` the order argument).
        if b.lo == b.hi {
            return point_times(self, b.lo);
        }
        if self.lo == self.hi {
            return point_times(b, self.lo);
        }
        self.general_product(b)
    }
}

impl Ivl {
    /// `self * Ivl::from(c)`, bit for bit, for every `c`: a number takes the product's own
    /// point case, and a NaN `c` gives NaN end products and the whole line either way.
    #[must_use]
    #[inline]
    pub fn times_point(self, c: f64) -> Self {
        point_times(self, c)
    }

    /// The product by the factors' signs where both are finite and in order, else by the four
    /// end products: the same bits either way.
    #[inline]
    fn general_product(self, b: Self) -> Self {
        self.signed_product(b)
            .unwrap_or_else(|| self.four_products(b))
    }

    /// The running minimum and maximum of the four end products, any NaN among them the
    /// whole line.
    #[cold]
    #[inline(never)]
    fn four_products(self, b: Self) -> Self {
        let p0 = product(self.lo, b.lo);
        let rest = [
            product(self.lo, b.hi),
            product(self.hi, b.lo),
            product(self.hi, b.hi),
        ];
        let mut lo = p0;
        let mut hi = p0;
        for pi in rest {
            if pi.is_nan() {
                return Self::whole();
            }
            lo = cmin(lo, pi);
            hi = cmax(hi, pi);
        }
        Self::checked(lo, hi)
    }

    /// [`Self::four_products`] by the factors' signs, two end products where neither factor
    /// holds 0 inside it and four where both do; `None` unless both are finite and in order.
    ///
    /// The same bits. The product rounded to nearest is monotone in each factor, so for
    /// ordered factors the end products these cases pick are the least and the greatest of
    /// the four as values: `a.lo >= 0` gives every `x` of `a` non-negative, and so on. Two
    /// doubles of one value differ only as `0` and `-0`, which [`Self::checked`] takes to the
    /// same ends (`-1e-300` and `1e-300`). Finite factors give no NaN product, so the four's
    /// NaN test never passes either.
    #[inline]
    fn signed_product(self, b: Self) -> Option<Self> {
        let a = self;
        // Each comparison fails for a NaN; with the order, these make all four ends finite.
        let finite = a.lo > f64::NEG_INFINITY
            && a.hi < f64::INFINITY
            && b.lo > f64::NEG_INFINITY
            && b.hi < f64::INFINITY;
        if !(finite && a.lo <= a.hi && b.lo <= b.hi) {
            return None;
        }
        let (lo, hi) = if a.lo >= 0.0 {
            if b.lo >= 0.0 {
                (product(a.lo, b.lo), product(a.hi, b.hi))
            } else if b.hi <= 0.0 {
                (product(a.hi, b.lo), product(a.lo, b.hi))
            } else {
                (product(a.hi, b.lo), product(a.hi, b.hi))
            }
        } else if a.hi <= 0.0 {
            if b.lo >= 0.0 {
                (product(a.lo, b.hi), product(a.hi, b.lo))
            } else if b.hi <= 0.0 {
                (product(a.hi, b.hi), product(a.lo, b.lo))
            } else {
                (product(a.lo, b.hi), product(a.lo, b.lo))
            }
        } else if b.lo >= 0.0 {
            (product(a.lo, b.hi), product(a.hi, b.hi))
        } else if b.hi <= 0.0 {
            (product(a.hi, b.lo), product(a.lo, b.lo))
        } else {
            (
                cmin(product(a.lo, b.hi), product(a.hi, b.lo)),
                cmax(product(a.lo, b.lo), product(a.hi, b.hi)),
            )
        };
        Some(Self::checked(lo, hi))
    }
}

/// `x * [c, c]`, the bits of the general product: its four products are `x.lo c, x.lo c,
/// x.hi c, x.hi c` (or `c x.lo, c x.lo, ...`, the same values: IEEE multiplication
/// commutes), so the running minimum and maximum over them is the one over `x.lo c, x.hi c`
/// (`cmin` and `cmax` keep the first of equal values, and a repeated value changes neither),
/// and any NaN among them is a NaN among these (a NaN `c` makes every one NaN).
#[inline]
fn point_times(x: Ivl, c: f64) -> Ivl {
    let (p0, p1) = (product(x.lo, c), product(x.hi, c));
    // A NaN `p0` with a number `p1` reaches `checked` as `cmin`'s first argument and makes
    // it the whole line there; one test for both says the same.
    if p0.is_nan() || p1.is_nan() {
        return Ivl::whole();
    }
    Ivl::new(round_down(cmin(p0, p1)), round_up(cmax(p0, p1)))
}

impl Div for Ivl {
    type Output = Self;
    #[inline]
    fn div(self, b: Self) -> Self {
        let excludes_zero = b.lo > 0.0 || b.hi < 0.0;
        if !excludes_zero {
            return Self::whole();
        }
        self * Self::checked(1.0 / b.hi, 1.0 / b.lo)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The product by the factors' signs is the four-product one bit for bit, on random and
    /// special ends (signed zeros, infinities, NaN, subnormals, overflow), ordered or not.
    #[test]
    fn the_sign_cases_give_the_four_products_bit_for_bit() {
        let mut pool = vec![
            0.0,
            -0.0,
            1.0,
            -1.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE / 4.0,
            1e-300,
            -1e-300,
            1e-8,
            1e300,
            -1e300,
            f64::MAX,
            5e-324,
        ];
        let mut state = 0x2545_F491_4F6C_DD1D_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for _ in 0..24 {
            let m = (next() >> 11) as f64 / (1_u64 << 53) as f64 - 0.5;
            let e = (next() % 80) as i32 - 40;
            pool.push(m * crate::fmath::powi(2.0, e * 8));
        }
        let ivls: Vec<Ivl> = pool
            .iter()
            .flat_map(|&l| pool.iter().map(move |&h| Ivl { lo: l, hi: h }))
            .collect();
        let mut taken = 0_usize;
        for &a in &ivls {
            for &b in &ivls {
                let y = a.four_products(b);
                let x = a.general_product(b);
                assert!(
                    x.lo.to_bits() == y.lo.to_bits() && x.hi.to_bits() == y.hi.to_bits(),
                    "{a:?} * {b:?}: {x:?} against {y:?}"
                );
                taken += usize::from(a.signed_product(b).is_some());
            }
        }
        // Most pairs of this pool are finite and in order; the sign cases were met.
        assert!(taken > ivls.len() * ivls.len() / 8, "{taken}");
    }

    /// A product with a point factor is the four-product one bit for bit, on random and
    /// special ends (signed zeros, infinities, NaN, subnormals), the point on either side,
    /// and so is [`Ivl::times_point`] (a NaN point among them).
    #[test]
    fn a_point_factor_gives_the_general_product_bit_for_bit() {
        let specials = [
            0.0,
            -0.0,
            1.0,
            -1.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE / 4.0,
            1e-300,
            -1e-300,
            1e300,
            -1e300,
            5e-324,
        ];
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut pool: Vec<f64> = specials.to_vec();
        for _ in 0..60 {
            let m = (next() >> 11) as f64 / (1_u64 << 53) as f64 - 0.5;
            let e = (next() % 80) as i32 - 40;
            pool.push(m * crate::fmath::powi(2.0, e * 8));
        }
        let same = |a: Ivl, b: Ivl| {
            let (x, y) = (a * b, a.four_products(b));
            assert!(
                x.lo.to_bits() == y.lo.to_bits() && x.hi.to_bits() == y.hi.to_bits(),
                "{a:?} * {b:?}: {x:?} against {y:?}"
            );
        };
        for &c in &pool {
            for &l in &pool {
                for &h in &pool {
                    let x = Ivl { lo: l, hi: h };
                    let pt = Ivl { lo: c, hi: c };
                    same(x, pt);
                    same(pt, x);
                    let (t, y) = (x.times_point(c), x.four_products(pt));
                    assert!(
                        t.lo.to_bits() == y.lo.to_bits() && t.hi.to_bits() == y.hi.to_bits(),
                        "{x:?} times {c:?}: {t:?} against {y:?}"
                    );
                }
            }
        }
    }

    /// The integer product is the floating one bit for bit, over every pair of binades
    /// whose product can be subnormal (random significands and signs, a fixed seed), on
    /// both sides of that window, and on the special values.
    #[test]
    fn the_product_is_the_floating_one_bit_for_bit() {
        let same = |a: f64, b: f64| {
            let (p, e) = (product(a, b), a * b);
            assert!(
                p.to_bits() == e.to_bits() || (p.is_nan() && e.is_nan()),
                "{a:e} * {b:e}: {p:e} against {e:e}"
            );
        };
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for ea in (1_u64..1030).step_by(7) {
            for d in 960_u64..1030 {
                let Some(eb) = d.checked_sub(ea).filter(|&e| (1..0x7ff).contains(&e)) else {
                    continue;
                };
                for _ in 0..40 {
                    let a = f64::from_bits((next() & (1 << 63)) | (ea << 52) | (next() >> 12));
                    let b = f64::from_bits((next() & (1 << 63)) | (eb << 52) | (next() >> 12));
                    same(a, b);
                }
                // exact powers of two and all-ones significands: the ties and the edges
                same(f64::from_bits(ea << 52), f64::from_bits(eb << 52));
                same(
                    f64::from_bits((ea << 52) | ((1 << 52) - 1)),
                    f64::from_bits((eb << 52) | ((1 << 52) - 1)),
                );
                same(
                    f64::from_bits((ea << 52) | (1 << 51)),
                    f64::from_bits((eb << 52) | 1),
                );
            }
        }
        for (a, b) in [
            (0.0, 1.0e-300),
            (-0.0, 3.0),
            (f64::MIN_POSITIVE, 0.5),
            (f64::MIN_POSITIVE / 8.0, 3.0),
            (1.0e-300, 1.0e-10),
            (-1.0e-300, 1.0e-300),
            (f64::INFINITY, 1.0e-300),
            (f64::NAN, 1.0),
            (1.0e-160, 1.0e-160),
        ] {
            same(a, b);
            same(b, a);
        }
    }

    /// The integer widening is the floating expression bit for bit: over every binade
    /// from the least normal number to past the threshold (random significands, a fixed
    /// seed), at the ends, and on the special values.
    #[test]
    fn the_widening_is_the_expression_bit_for_bit() {
        let expr = |x: f64| x.abs() * WIDEN_REL + WIDEN_ABS;
        let same = |x: f64| {
            let (w, e) = (widening(x), expr(x));
            assert!(
                w.to_bits() == e.to_bits() || (w.is_nan() && e.is_nan()),
                "{x:e}: {w:e} against {e:e}"
            );
        };
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        // biased exponents 1 (the least normal binade) to 60 (about 1e-290)
        for e in 1_u64..=60 {
            for _ in 0..20_000 {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                let x = f64::from_bits((e << 52) | (seed & ((1 << 52) - 1)));
                same(x);
                same(-x);
            }
            same(f64::from_bits(e << 52));
            same(f64::from_bits((e << 52) | ((1 << 52) - 1)));
        }
        for x in [
            0.0,
            -0.0,
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE / 4.0,
            f64::from_bits(1),
            f64::from_bits((1 << 52) - 1),
            1.0e-310,
            -3.0e-320,
            WIDEN_TINY,
            f64::from_bits(WIDEN_TINY.to_bits() - 1),
            1.0e-300,
            -1.0e-300,
            1.0,
            f64::INFINITY,
            f64::NAN,
        ] {
            same(x);
        }
    }

    /// The scaled widening is the integer one and the expression bit for bit where it
    /// answers, and refuses only a product on a half-integer of the subnormal grid: on
    /// every subnormal binade and every binade under the threshold (random significands, a
    /// fixed seed), and densely at both roundings' boundaries, where a double rounding would
    /// show: the doubles nearest each product `m + 1/2` (the first rounding's ties) and each
    /// product `(2k + 1) 2^24` (the second's, a half of 1e-300's grid), eight either side.
    #[test]
    fn the_scaled_widening_is_the_integer_one_bit_for_bit() {
        let expr = |x: f64| x * WIDEN_REL + WIDEN_ABS;
        let mut refused = 0_usize;
        let mut check = |a: f64| {
            if !(a > 0.0 && a < WIDEN_TINY) {
                return;
            }
            let e = expr(a);
            let t = widening_tiny(a).expect("the integer form answers every tiny end");
            assert_eq!(
                t.to_bits(),
                e.to_bits(),
                "{a:e}: integer {t:e} against {e:e}"
            );
            assert_eq!(widening(a).to_bits(), e.to_bits(), "{a:e}");
            if let Some(s) = widening_scaled(a) {
                assert_eq!(s.to_bits(), e.to_bits(), "{a:e}: {s:e} against {e:e}");
            } else {
                // only a half-integer product, exactly as rounded to 53 bits
                let p = (a * TWO_600) * WIDEN_REL_S;
                assert_eq!(p.fract(), 0.5, "{a:e} refused off a tie");
                refused += 1;
            }
        };
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        // biased exponents 0 (subnormal) to the threshold's (about 9e-293: 52)
        let top = WIDEN_TINY.to_bits() >> 52;
        for e in 0..=top {
            for _ in 0..20_000 {
                check(f64::from_bits((e << 52) | (next() & ((1 << 52) - 1))));
            }
            check(f64::from_bits(e << 52));
            check(f64::from_bits((e << 52) | ((1 << 52) - 1)));
        }
        for bits in 1..4096 {
            check(f64::from_bits(bits));
        }
        // the doubles nearest a product `target` (in units of 2^-1074), eight either side
        let around = |target: f64, check: &mut dyn FnMut(f64)| {
            let a = (target / WIDEN_REL_S) * TWO_M600;
            let b = a.to_bits();
            for d in 0..=16 {
                check(f64::from_bits((b + d).saturating_sub(8)));
            }
        };
        let limit = (WIDEN_TINY * TWO_600) * WIDEN_REL_S;
        // products from 2^-2 to the threshold's, 64 targets in each binade, plus the
        // ends near the hot 1e-300 to 1e-290
        let mut targets = Vec::new();
        let mut lo = 0.25_f64;
        while lo < limit {
            for _ in 0..64 {
                let m = (lo + (next() >> 11) as f64 * lo / (1_u64 << 53) as f64).floor();
                targets.push(m + 0.5);
                let k = (m / f64::from(1_u32 << 25)).floor();
                targets.push((2.0 * k + 1.0) * f64::from(1_u32 << 24));
            }
            lo *= 2.0;
        }
        for x in [1.0e-300, 2.0e-300, 3.0e-300, 1.0e-299, 1.0e-295, 1.0e-290] {
            let m = ((x * TWO_600) * WIDEN_REL_S).floor();
            for j in 0..256 {
                targets.push(m + f64::from(j) + 0.5);
            }
        }
        for t in targets {
            if t < limit {
                around(t, &mut check);
            }
        }
        // the ties were met, so the integer form's part was checked too
        assert!(refused > 0);
    }

    #[test]
    fn operations_enclose_their_exact_results() {
        let a = Ivl::new(1.0, 2.0);
        let b = Ivl::new(-3.0, 0.5);
        let s = a + b;
        assert!(s.lo < -2.0 && s.hi > 2.5);
        let d = a - b;
        assert!(d.lo < 0.5 && d.hi > 5.0);
        let m = a * b;
        assert!(m.lo < -6.0 && m.hi > 1.0);
        assert!(m.lo > -6.0 - 1e-14 && m.hi < 1.0 + 1e-14);
        // 1 / 3 is not a double: the quotient's interval straddles it
        let q = Ivl::from(1.0) / Ivl::from(3.0);
        assert!(q.lo < 1.0 / 3.0 && q.hi > 1.0 / 3.0);
        assert!(q.is_positive());
    }

    #[test]
    fn undefined_results_are_the_whole_line() {
        assert_eq!(Ivl::from(1.0) / Ivl::new(-1.0, 1.0), Ivl::whole());
        assert_eq!(Ivl::new(-2.0, -1.0).sqrt(), Ivl::whole());
        assert_eq!(Ivl::whole() * Ivl::from(0.0), Ivl::whole());
        assert_eq!(Ivl::from(f64::NAN) + Ivl::from(1.0), Ivl::whole());
        // a NaN in the first product is kept by std::min and caught by sm_Checked
        assert_eq!(Ivl::new(f64::NAN, 1.0) * Ivl::from(2.0), Ivl::whole());
    }

    #[test]
    fn ulp_operations_enclose_one_ulp_outward_and_keep_exact_identities() {
        // 0.1 + 0.2 rounds to 0.30000000000000004; the exact sum of the two doubles is
        // within one ulp of it
        let s = Ivl::from(0.1).add_ulp(Ivl::from(0.2));
        let r: f64 = 0.1 + 0.2;
        assert_eq!(s.hi, f64::from_bits(r.to_bits() + 1));
        assert_eq!(s.lo, f64::from_bits(r.to_bits() - 1));
        let q = Ivl::from(1.0).div_ulp(Ivl::from(3.0));
        assert!(q.lo < 1.0 / 3.0 && q.hi > 1.0 / 3.0);
        assert_eq!(Ivl::from(1.0).div_ulp(Ivl::new(-1.0, 1.0)), Ivl::whole());
        let m = Ivl::new(1.0, 2.0).mul_ulp(Ivl::new(-3.0, 0.5));
        assert!(m.lo < -6.0 && m.hi > 1.0 && m.lo > -6.0 - 1e-14 && m.hi < 1.0 + 1e-14);
        // exact identities stay exact
        let x = Ivl::new(0.3, 0.7);
        assert_eq!(x.add_ulp(Ivl::from(0.0)), x);
        assert_eq!(x.mul_ulp(Ivl::from(1.0)), x);
        assert_eq!(x.mul_ulp(Ivl::from(0.0)), Ivl::from(0.0));
        assert_eq!(x.div_ulp(Ivl::from(1.0)), x);
        assert_eq!(Ivl::from(0.3).sub_ulp(Ivl::from(0.3)), Ivl::from(0.0));
        assert_eq!(Ivl::from(0.3).div_ulp(Ivl::from(0.3)), Ivl::from(1.0));
        // a wide interval minus itself holds every difference of its numbers
        let d = x.sub_ulp(x);
        assert!(d.lo < 0.3 - 0.7 && d.hi > 0.7 - 0.3);
        // not finite: the whole line, even times an exact 0
        assert_eq!(Ivl::whole().mul_ulp(Ivl::from(0.0)), Ivl::whole());
        assert_eq!(
            Ivl::from(f64::MAX).add_ulp(Ivl::from(f64::MAX)),
            Ivl::whole()
        );
        assert_eq!((-0.0_f64).next_up(), f64::from_bits(1));
        assert_eq!((-f64::from_bits(1)).next_up(), -0.0);
        assert_eq!(f64::MAX.next_up(), f64::INFINITY);
    }

    #[test]
    fn sqrt_mag_mid_hull() {
        let r = Ivl::new(-1.0, 4.0).sqrt();
        assert!(r.lo < 0.0 && r.lo > -1e-299 && r.hi > 2.0 && r.hi < 2.0 + 1e-15);
        assert_eq!(Ivl::new(-3.0, 2.0).mag(), 3.0);
        assert_eq!(Ivl::new(-3.0, 2.0).mid(), -0.5);
        assert_eq!(
            Ivl::new(0.0, 1.0).hull(Ivl::new(-1.0, 0.5)),
            Ivl::new(-1.0, 1.0)
        );
    }

    /// Row PF2067: the one-ulp outward operations enclose a true value that rounds away. A
    /// product or quotient that underflows to 0 keeps the true value (2^-1200, its sign
    /// either way) strictly inside a widened interval about 0; a sum or product that
    /// overflows is the whole line, which holds the true value past `f64::MAX`.
    #[test]
    fn the_ulp_operations_enclose_what_rounds_to_zero_or_overflows() {
        let tiny = Ivl::from(crate::fmath::powi(2.0, -600));
        let huge = Ivl::from(crate::fmath::powi(2.0, 600));
        let holds_zero_side = |x: Ivl, positive: bool| {
            if positive {
                x.lo <= 0.0 && x.hi > 0.0
            } else {
                x.lo < 0.0 && x.hi >= 0.0
            }
        };
        let neg_tiny = Ivl::from(-crate::fmath::powi(2.0, -600));
        // 2^-600 * 2^-600 = 2^-1200, below the least subnormal: the product rounds to 0
        assert!(
            holds_zero_side(tiny.mul_ulp(tiny), true),
            "{:?}",
            tiny.mul_ulp(tiny)
        );
        assert!(holds_zero_side(neg_tiny.mul_ulp(tiny), false));
        assert!(holds_zero_side(tiny.mul_ulp(neg_tiny), false));
        assert!(holds_zero_side(neg_tiny.mul_ulp(neg_tiny), true));
        // 2^-600 / 2^600 = 2^-1200 too
        assert!(
            holds_zero_side(tiny.div_ulp(huge), true),
            "{:?}",
            tiny.div_ulp(huge)
        );
        assert!(holds_zero_side(neg_tiny.div_ulp(huge), false));
        let max = Ivl::from(f64::MAX);
        let whole = Ivl::whole();
        // f64::MAX + f64::MAX, -f64::MAX * 2 and f64::MAX / 0.5 overflow
        assert_eq!(max.add_ulp(max), whole);
        assert_eq!(Ivl::from(-f64::MAX).add_ulp(Ivl::from(-f64::MAX)), whole);
        assert_eq!(Ivl::from(-f64::MAX).mul_ulp(Ivl::from(2.0)), whole);
        assert_eq!(max.mul_ulp(max), whole);
        assert_eq!(max.div_ulp(Ivl::from(0.5)), whole);
        // an interval reaching f64::MAX overflows only at that end, and is still the whole
        // line, never a bound that excludes the true sum
        let reach = Ivl::new(1.0, f64::MAX);
        assert_eq!(reach.add_ulp(reach), whole);
    }
}
