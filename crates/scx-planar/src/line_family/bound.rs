// Written for solidcorex. Apache-2.0.
//! Enclosures with open or closed ends (the pin's `line_family::clip::Bound`).
//!
//! A [`Bound`] holds the exact real result of arithmetic on represented doubles. An end is
//! open when the exact value is proved strictly inside it: an error-free sum or product with
//! a nonzero residual lies strictly between two adjacent doubles. So a sign is decided even
//! when an end is zero, and rounding never decides a contact. This is a filter: what it
//! cannot decide is [`HatchError::Undecided`], never guessed.

use scx_num::eft::{fma, two_sum};

use super::HatchError;

type Result<T> = core::result::Result<T, HatchError>;

pub(crate) const UNCERTAIN: HatchError = HatchError::Undecided;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Bound {
    pub(crate) lo: f64,
    pub(crate) hi: f64,
    pub(crate) lo_open: bool,
    pub(crate) hi_open: bool,
}

impl Bound {
    pub(crate) fn point(x: f64) -> Result<Self> {
        Self::new(x, x)
    }

    pub(crate) fn new(lo: f64, hi: f64) -> Result<Self> {
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Ok(Self {
                lo,
                hi,
                lo_open: false,
                hi_open: false,
            })
        } else {
            Err(UNCERTAIN)
        }
    }

    /// The enclosure of an exact dyadic parameter: open when its neighbours differ.
    pub(crate) fn parameter(value: super::phase::Param) -> Result<Self> {
        let mut bound = Self::new(value.lo(), value.hi())?;
        bound.lo_open = value.lo() != value.hi();
        bound.hi_open = bound.lo_open;
        let nearest = value.nearest();
        if nearest.is_finite() && nearest >= bound.lo && nearest <= bound.hi {
            Ok(bound)
        } else {
            Err(UNCERTAIN)
        }
    }

    pub(crate) fn add(self, other: Self) -> Result<Self> {
        let low = sum(self.lo, other.lo)?;
        let high = sum(self.hi, other.hi)?;
        let mut result = Self::new(low.lo, high.hi)?;
        result.lo_open = low.lo_open || self.lo_open || other.lo_open;
        result.hi_open = high.hi_open || self.hi_open || other.hi_open;
        Ok(result)
    }

    pub(crate) const fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
            lo_open: self.hi_open,
            hi_open: self.lo_open,
        }
    }

    pub(crate) fn sub(self, other: Self) -> Result<Self> {
        self.add(other.neg())
    }

    pub(crate) fn mul(self, other: Self) -> Result<Self> {
        let mut result = Self {
            lo: f64::INFINITY,
            hi: f64::NEG_INFINITY,
            lo_open: true,
            hi_open: true,
        };
        for (a, a_open) in [(self.lo, self.lo_open), (self.hi, self.hi_open)] {
            for (b, b_open) in [(other.lo, other.lo_open), (other.hi, other.hi_open)] {
                let v = product(a, b)?;
                // A zero factor makes the product attainable whatever the other end is.
                let open = (a_open && b != 0.0) || (b_open && a != 0.0);
                result.take(v, open, open);
            }
        }
        Self::new(result.lo, result.hi)?;
        Ok(result)
    }

    pub(crate) fn div(self, other: Self) -> Result<Self> {
        if other.lo <= 0.0 && other.hi >= 0.0 {
            return Err(UNCERTAIN);
        }
        let mut result = Self {
            lo: f64::INFINITY,
            hi: f64::NEG_INFINITY,
            lo_open: true,
            hi_open: true,
        };
        for (a, a_open) in [(self.lo, self.lo_open), (self.hi, self.hi_open)] {
            for (b, b_open) in [(other.lo, other.lo_open), (other.hi, other.hi_open)] {
                let q = a / b;
                let mut v = if a == 0.0 || b.abs() == 1.0 || a == b || a == -b {
                    Self::point(q)?
                } else {
                    // A rounded quotient lies strictly between its neighbours, even an
                    // exact one.
                    let mut bound = Self::new(q.next_down(), q.next_up())?;
                    bound.lo_open = true;
                    bound.hi_open = true;
                    bound
                };
                let open = a_open || (b_open && a != 0.0);
                v.lo_open |= open;
                v.hi_open |= open;
                result.take(v, false, false);
            }
        }
        Self::new(result.lo, result.hi)?;
        Ok(result)
    }

    /// Widens `self` by `v`, its ends open when `v`'s (or the extra flags) are.
    fn take(&mut self, v: Self, lo_extra: bool, hi_extra: bool) {
        let lo_open = lo_extra || v.lo_open;
        let hi_open = hi_extra || v.hi_open;
        if v.lo < self.lo {
            self.lo = v.lo;
            self.lo_open = lo_open;
        } else if v.lo == self.lo {
            self.lo_open &= lo_open;
        }
        if v.hi > self.hi {
            self.hi = v.hi;
            self.hi_open = hi_open;
        } else if v.hi == self.hi {
            self.hi_open &= hi_open;
        }
    }

    pub(crate) fn sign(self) -> Result<i8> {
        if self.lo > 0.0 || (self.lo == 0.0 && self.lo_open) {
            Ok(1)
        } else if self.hi < 0.0 || (self.hi == 0.0 && self.hi_open) {
            Ok(-1)
        } else if self.lo == 0.0 && self.hi == 0.0 {
            Ok(0)
        } else {
            Err(UNCERTAIN)
        }
    }

    pub(crate) fn middle(self) -> Result<f64> {
        let value = self.lo + (self.hi - self.lo) * 0.5;
        if value.is_finite() && value >= self.lo && value <= self.hi {
            Ok(value)
        } else {
            Err(UNCERTAIN)
        }
    }
}

/// The enclosure of an exact sum (gradual underflow included); exact sums stay points.
pub(crate) fn sum(a: f64, b: f64) -> Result<Bound> {
    let (value, error) = two_sum(a, b);
    if !value.is_finite() || !error.is_finite() {
        return Err(UNCERTAIN);
    }
    residual_bound(value, error)
}

/// The enclosure of an exact product.
pub(crate) fn product(a: f64, b: f64) -> Result<Bound> {
    let value = a * b;
    if !value.is_finite() {
        return Err(UNCERTAIN);
    }
    if a == 0.0 || b == 0.0 || a.abs() == 1.0 || b.abs() == 1.0 {
        return Bound::point(value);
    }
    // The exact product's quantum from both operands: below the least subnormal, even a
    // normal product can have a residual that rounds to zero, so the enclosure stays closed.
    if quantum_exponent(a) + quantum_exponent(b) < -1074 {
        return Bound::new(value.next_down(), value.next_up());
    }
    let error = fma(a, b, -value);
    if !error.is_finite() {
        return Err(UNCERTAIN);
    }
    residual_bound(value, error)
}

/// `value` and the neighbour on `error`'s side, open when the residual is nonzero.
fn residual_bound(value: f64, error: f64) -> Result<Bound> {
    let mut bound = Bound::new(
        if error < 0.0 {
            value.next_down()
        } else {
            value
        },
        if error > 0.0 { value.next_up() } else { value },
    )?;
    bound.lo_open = error != 0.0;
    bound.hi_open = error != 0.0;
    Ok(bound)
}

fn quantum_exponent(value: f64) -> i32 {
    let exponent = ((value.to_bits() >> 52) & 0x7ff) as i32;
    if exponent == 0 {
        -1074
    } else {
        exponent - 1075
    }
}

pub(crate) fn difference(a: f64, b: f64) -> Result<Bound> {
    sum(a, -b)
}
