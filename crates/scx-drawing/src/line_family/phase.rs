// Written for solidcorex. Apache-2.0.
//! Exact stored-binary64 phase arithmetic within a fixed, checked integer envelope (the
//! pin's `line_family::phase`).
//!
//! A [`Dyadic`] is `coefficient * 2^exponent` exactly, its coefficient odd (or zero) and
//! within `i128`. Member offsets, dash phases, prefixes and periods are formed exactly, and
//! only [`Dyadic::param`] rounds: once, to nearest-even, with the two neighbouring doubles
//! that enclose the exact value. Every operation charges fixed work up front, failures too.

use super::{HatchError, Tally};

type Result<T> = core::result::Result<T, HatchError>;

const MIN_EXPONENT: i32 = -1074;
const MAX_EXPONENT: i32 = 1023;
const ENVELOPE: HatchError = HatchError::Envelope;

/// Exact `coefficient * 2^exponent`; a nonzero coefficient is odd and never `i128::MIN`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Dyadic {
    coefficient: i128,
    exponent: i32,
}

/// The tight finite neighbours of an exact parameter and its one nearest-even rounding.
/// Only [`Dyadic::param`] makes one.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Param {
    lo: f64,
    hi: f64,
    nearest: f64,
}

impl Param {
    pub(crate) const fn lo(self) -> f64 {
        self.lo
    }

    pub(crate) const fn hi(self) -> f64 {
        self.hi
    }

    pub(crate) const fn nearest(self) -> f64 {
        self.nearest
    }
}

impl Dyadic {
    pub(crate) const ZERO: Self = Self {
        coefficient: 0,
        exponent: 0,
    };

    #[cfg(test)]
    pub(crate) fn from_parts(coefficient: i128, exponent: i32, t: &mut Tally<'_>) -> Result<Self> {
        t.work(2)?;
        normalize(coefficient, exponent)
    }

    #[cfg(test)]
    pub(crate) const fn parts(self) -> (i128, i32) {
        (self.coefficient, self.exponent)
    }

    /// The exact value of a finite double.
    pub(crate) fn from_f64(value: f64, t: &mut Tally<'_>) -> Result<Self> {
        t.work(2)?;
        if !value.is_finite() {
            return Err(ENVELOPE);
        }
        let bits = value.to_bits();
        let field = i32::try_from((bits >> 52) & 0x7ff).map_err(|_| ENVELOPE)?;
        let fraction = bits & ((1u64 << 52) - 1);
        let (significand, exponent) = if field == 0 {
            (fraction, MIN_EXPONENT)
        } else {
            (fraction | (1u64 << 52), field - 1075)
        };
        let magnitude = i128::from(significand);
        let coefficient = if bits >> 63 == 0 {
            magnitude
        } else {
            magnitude.checked_neg().ok_or(ENVELOPE)?
        };
        normalize(coefficient, exponent)
    }

    pub(crate) fn add(self, rhs: Self, t: &mut Tally<'_>) -> Result<Self> {
        t.work(4)?;
        if self.coefficient == 0 {
            return Ok(rhs);
        }
        if rhs.coefficient == 0 {
            return Ok(self);
        }
        let (a, b, exponent) = align(self, rhs)?;
        normalize(a.checked_add(b).ok_or(ENVELOPE)?, exponent)
    }

    pub(crate) fn sub(self, rhs: Self, t: &mut Tally<'_>) -> Result<Self> {
        t.work(4)?;
        if rhs.coefficient == 0 {
            return Ok(self);
        }
        if self == rhs {
            return Ok(Self::ZERO);
        }
        if self.coefficient == 0 {
            return normalize(rhs.coefficient.checked_neg().ok_or(ENVELOPE)?, rhs.exponent);
        }
        let (a, b, exponent) = align(self, rhs)?;
        normalize(a.checked_sub(b).ok_or(ENVELOPE)?, exponent)
    }

    /// `self * index`, exactly.
    pub(crate) fn mul_index(self, index: i64, t: &mut Tally<'_>) -> Result<Self> {
        t.work(4)?;
        if index == 0 || self.coefficient == 0 {
            return Ok(Self::ZERO);
        }
        // Widen before the sign (i64::MIN included); take the powers of two out first so an
        // exact scale does not grow the coefficient.
        let factor = i128::from(index);
        let shift = factor.trailing_zeros();
        let odd = factor.checked_shr(shift).ok_or(ENVELOPE)?;
        let exponent = self
            .exponent
            .checked_add(i32::try_from(shift).map_err(|_| ENVELOPE)?)
            .ok_or(ENVELOPE)?;
        normalize(self.coefficient.checked_mul(odd).ok_or(ENVELOPE)?, exponent)
    }

    /// `floor(self / positive)`, exactly.
    pub(crate) fn floor_ratio(self, positive: Self, t: &mut Tally<'_>) -> Result<i128> {
        t.work(4)?;
        if !positive.is_positive() {
            return Err(ENVELOPE);
        }
        if self.coefficient == 0 {
            return Ok(0);
        }
        let (numerator, denominator, _) = align(self, positive)?;
        // A positive denominator makes Euclidean division the floor, negatives too.
        numerator.checked_div_euclid(denominator).ok_or(ENVELOPE)
    }

    pub(crate) const fn is_positive(self) -> bool {
        self.coefficient > 0
    }

    /// The enclosing neighbours and the nearest-even double.
    pub(crate) fn param(self, t: &mut Tally<'_>) -> Result<Param> {
        t.work(4)?;
        if self.coefficient == 0 {
            return Ok(Param {
                lo: 0.0,
                hi: 0.0,
                nearest: 0.0,
            });
        }
        let magnitude = self.coefficient.unsigned_abs();
        let width = magnitude.bit_width();
        let leading = self
            .exponent
            .checked_add(i32::try_from(width).map_err(|_| ENVELOPE)?)
            .and_then(|n| n.checked_sub(1))
            .ok_or(ENVELOPE)?;
        let (lower, upper, rounded) = if leading < -1022 {
            // Every admitted dyadic is a multiple of the least subnormal, so a subnormal
            // result is exact.
            let shift = u32::try_from(self.exponent.checked_add(1074).ok_or(ENVELOPE)?)
                .map_err(|_| ENVELOPE)?;
            let limit = ((1u128 << 52) - 1).checked_shr(shift).ok_or(ENVELOPE)?;
            if magnitude > limit {
                return Err(ENVELOPE);
            }
            let fraction = magnitude.checked_shl(shift).ok_or(ENVELOPE)?;
            let value = f64::from_bits(u64::try_from(fraction).map_err(|_| ENVELOPE)?);
            (value, value, value)
        } else {
            let (significand, remainder, round_up) = if width > 53 {
                let shift = width - 53;
                let unit = 1u128.checked_shl(shift).ok_or(ENVELOPE)?;
                let significand = magnitude.checked_shr(shift).ok_or(ENVELOPE)?;
                let remainder = magnitude & (unit - 1);
                let half = unit >> 1;
                (
                    significand,
                    remainder,
                    remainder > half || (remainder == half && significand & 1 != 0),
                )
            } else {
                (magnitude.checked_shl(53 - width).ok_or(ENVELOPE)?, 0, false)
            };
            let lower = normal_value(significand, leading)?;
            let upper = if remainder == 0 {
                lower
            } else {
                lower.next_up()
            };
            // The adjacent value also carries into the next binade.
            (lower, upper, if round_up { upper } else { lower })
        };
        let param = if self.coefficient < 0 {
            Param {
                lo: -upper,
                hi: -lower,
                nearest: -rounded,
            }
        } else {
            Param {
                lo: lower,
                hi: upper,
                nearest: rounded,
            }
        };
        if !param.lo.is_finite()
            || !param.hi.is_finite()
            || !param.nearest.is_finite()
            || param.lo > param.nearest
            || param.nearest > param.hi
        {
            return Err(ENVELOPE);
        }
        Ok(param)
    }
}

fn normalize(coefficient: i128, exponent: i32) -> Result<Dyadic> {
    if coefficient == i128::MIN || !(MIN_EXPONENT..=MAX_EXPONENT).contains(&exponent) {
        return Err(ENVELOPE);
    }
    if coefficient == 0 {
        return Ok(Dyadic::ZERO);
    }
    let shift = coefficient.trailing_zeros();
    let exponent = exponent
        .checked_add(i32::try_from(shift).map_err(|_| ENVELOPE)?)
        .ok_or(ENVELOPE)?;
    if !(MIN_EXPONENT..=MAX_EXPONENT).contains(&exponent) {
        return Err(ENVELOPE);
    }
    Ok(Dyadic {
        coefficient: coefficient.checked_shr(shift).ok_or(ENVELOPE)?,
        exponent,
    })
}

fn align(a: Dyadic, b: Dyadic) -> Result<(i128, i128, i32)> {
    let exponent = a.exponent.min(b.exponent);
    Ok((
        aligned_coefficient(a, exponent)?,
        aligned_coefficient(b, exponent)?,
        exponent,
    ))
}

fn aligned_coefficient(value: Dyadic, exponent: i32) -> Result<i128> {
    let shift = u32::try_from(value.exponent.checked_sub(exponent).ok_or(ENVELOPE)?)
        .map_err(|_| ENVELOPE)?;
    let limit = i128::MAX.checked_shr(shift).ok_or(ENVELOPE)?;
    if value.coefficient.checked_abs().ok_or(ENVELOPE)? > limit {
        return Err(ENVELOPE);
    }
    // The magnitude test above proves the shift loses no bits and cannot overflow.
    value.coefficient.checked_shl(shift).ok_or(ENVELOPE)
}

fn normal_value(significand: u128, leading: i32) -> Result<f64> {
    if !(-1022..=MAX_EXPONENT).contains(&leading)
        || !((1u128 << 52)..(1u128 << 53)).contains(&significand)
    {
        return Err(ENVELOPE);
    }
    let exponent =
        u64::try_from(leading.checked_add(1023).ok_or(ENVELOPE)?).map_err(|_| ENVELOPE)?;
    let fraction = u64::try_from(significand - (1u128 << 52)).map_err(|_| ENVELOPE)?;
    Ok(f64::from_bits((exponent << 52) | fraction))
}
