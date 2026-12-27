// Written for solidcorex. Apache-2.0.
//! A parameter of a directrix, kept closely enough to tell two of them apart that differ by little
//! and are large: a segment may take 2²⁶ of the parameter and the one after it 2⁻²⁵.

use scx_num::eft::{fast_two_sum, two_prod, two_sum};

/// More than any sum, product or quotient here is off by, for one of its size: two doubles hold it to
/// about 2⁻¹⁰⁴.
const ROUNDING: f64 = 1.0 / (1_u128 << 99) as f64;

/// The sum of two doubles, and how far (`off`) the number may be from it. One of the file is exact.
#[derive(Clone, Copy, Debug)]
pub(super) struct At {
    hi: f64,
    lo: f64,
    off: f64,
}

impl At {
    pub const ZERO: Self = Self::of(0.0);

    pub const fn of(t: f64) -> Self {
        Self {
            hi: t,
            lo: 0.0,
            off: 0.0,
        }
    }

    /// The nearest double.
    pub const fn value(self) -> f64 {
        self.hi
    }

    /// How far it may be from what it stands for.
    pub const fn off(self) -> f64 {
        self.off
    }

    /// The same, `by` more in doubt.
    pub fn within(self, by: f64) -> Self {
        let off = self.off + by;
        Self { off, ..self }
    }

    fn made((hi, lo): (f64, f64), off: f64) -> Self {
        // The sum of the doubts is rounded too, and what is less than any normal double is lost.
        let lost = if lo == 0.0 && off == 0.0 {
            0.0
        } else {
            hi.abs() * ROUNDING + f64::MIN_POSITIVE
        };
        let off = off * (1.0 + 4.0 * f64::EPSILON) + lost;
        Self { hi, lo, off }
    }

    pub fn plus(self, other: Self) -> Self {
        let (s, e) = two_sum(self.hi, other.hi);
        let (t, f) = two_sum(self.lo, other.lo);
        let (s, e) = fast_two_sum(s, e + t);
        Self::made(fast_two_sum(s, e + f), self.off + other.off)
    }

    pub fn minus(self, other: Self) -> Self {
        let (hi, lo) = (-other.hi, -other.lo);
        self.plus(Self { hi, lo, ..other })
    }

    pub fn times(self, other: Self) -> Self {
        let (p, e) = two_prod(self.hi, other.hi);
        let off = self.hi.abs() * other.off + other.hi.abs() * self.off + self.off * other.off;
        let e = e + (self.hi * other.lo + self.lo * other.hi);
        Self::made(fast_two_sum(p, e), off * 1.5)
    }

    /// Not a number, or in any doubt, where `other` may be zero.
    pub fn over(self, other: Self) -> Self {
        let exact = Self { off: 0.0, ..other };
        let first = self.hi / other.hi;
        let left = self.minus(exact.times(Self::of(first)));
        let second = left.hi / other.hi;
        let left = left.minus(exact.times(Self::of(second)));
        let third = left.hi / other.hi;
        let (hi, lo) = fast_two_sum(first, second);
        let least = other.hi.abs() * 0.5 - other.off;
        let off = if least > 0.0 {
            (self.off + (hi.abs() * 1.5) * other.off) / least
        } else {
            f64::INFINITY
        };
        Self::made(fast_two_sum(hi, lo + third), off)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a double does not hold is held, with no doubt of it or as much as it is off by.
    #[test]
    fn small_beside_large() {
        let (large, small) = (67_108_864.0, 1.0 / 134_217_728.0);
        let whole = At::of(large).plus(At::of(5.0 * small));
        let left = whole.minus(At::of(large));
        assert_eq!(left.value(), 5.0 * small);
        assert!(left.off() < 1e-20, "{left:?}");
        let end = At::of(large + 4.0 * small);
        assert_eq!(whole.minus(end).value(), small);
        // A third, and three of them: one again, but for the doubt.
        let third = At::of(1.0).over(At::of(3.0));
        let one = third.times(At::of(3.0)).minus(At::of(1.0));
        assert!(
            one.value().abs() <= one.off() && one.off() < 1e-29,
            "{one:?}"
        );
        // A half in doubt by a tenth, of two.
        let half = At::of(1.0).within(0.2).over(At::of(2.0));
        assert_eq!(half.value(), 0.5);
        assert!((0.1..0.5).contains(&half.off()), "{half:?}");
        let none = At::of(1.0).over(At::ZERO).off();
        assert!(none.is_nan() || none.is_infinite(), "{none}");
    }
}
