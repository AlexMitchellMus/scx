// Written for solidcorex. Apache-2.0.
//! A number as a key: equal numbers have equal bits.
//!
//! `-0.0 == 0.0`, but their bits differ, and a NaN has many bit patterns. So a map keyed by
//! [`f64::to_bits`] can hold one place twice. The conventions (`docs/07-conventions.md` §6
//! rule 6) say where a key has to be by [`key_bits`] and where the plain bits are right.

/// The bits of `x` as a key, with `-0.0` as `+0.0` and every NaN as one: two numbers have the
/// same key exactly when they are equal, and all NaNs have one key of their own.
///
/// The keys are for looking up, not for sorting: they are not in the order of the numbers.
#[must_use]
#[inline]
pub const fn key_bits(x: f64) -> u64 {
    if x.is_nan() {
        // Which bits a NaN has depends on how it was made and on the compiler.
        return f64::NAN.to_bits();
    }
    // -0.0 + 0.0 is +0.0, and any other number stays as it is
    (x + 0.0).to_bits()
}

#[cfg(test)]
mod tests {
    use super::key_bits;

    /// Zeros, the ends of every range of doubles, and neighbours one step apart.
    fn numbers() -> Vec<f64> {
        let up = [
            0.0,
            f64::from_bits(1),
            f64::from_bits(2),
            f64::MIN_POSITIVE.next_down(),
            f64::MIN_POSITIVE,
            0.1,
            1.0_f64.next_down(),
            1.0,
            1.0_f64.next_up(),
            1e300,
            f64::MAX,
            f64::INFINITY,
        ];
        up.iter().flat_map(|&x| [x, -x]).collect()
    }

    #[test]
    fn numbers_have_one_key_exactly_when_they_are_equal() {
        for a in numbers() {
            for b in numbers() {
                assert_eq!(key_bits(a) == key_bits(b), a == b, "{a:e} {b:e}");
            }
        }
    }

    #[test]
    fn only_a_negative_zero_changes_its_bits() {
        assert_eq!(key_bits(-0.0), 0);
        for x in numbers() {
            if x != 0.0 || x.is_sign_positive() {
                assert_eq!(key_bits(x), x.to_bits(), "{x:e}");
            }
        }
    }

    /// Quiet and signalling, of either sign, with any payload.
    #[test]
    fn every_nan_has_the_same_key() {
        let one = key_bits(f64::NAN);
        for bits in [
            0x7FF8_0000_0000_0000,
            0xFFF8_0000_0000_0000,
            0x7FF0_0000_0000_0001,
            0xFFF0_0000_0000_0001,
            0x7FFF_FFFF_FFFF_FFFF,
            0xFFFF_FFFF_FFFF_FFFF,
        ] {
            let x = f64::from_bits(bits);
            assert!(x.is_nan());
            assert_eq!(key_bits(x), one, "{bits:x}");
        }
        assert!(numbers().iter().all(|&x| key_bits(x) != one));
    }
}
