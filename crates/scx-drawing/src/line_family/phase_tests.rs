// Written for solidcorex. Apache-2.0.
//! The pin's phase tests (research 81, N class) with integer and binary64 truth: every
//! expectation is a stored binary value or an integer identity, not a recorded output.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::budget::{Budget, Exhausted, Stop};

use super::phase::Dyadic;
use super::{Caps, HatchError, Tally};

type Outcome = Result<(), HatchError>;

fn with<R>(limit: u64, f: impl FnOnce(&mut Tally<'_>) -> R) -> (R, Budget) {
    let mut budget = Budget::new(limit);
    let stop = Stop::new();
    let r = {
        let mut t = Tally::new(Caps::default(), &mut budget, &stop);
        f(&mut t)
    };
    (r, budget)
}

fn run<R>(f: impl FnOnce(&mut Tally<'_>) -> R) -> R {
    with(u64::MAX, f).0
}

fn dyadic(coefficient: i128, exponent: i32) -> Dyadic {
    run(|t| Dyadic::from_parts(coefficient, exponent, t).unwrap())
}

fn from(value: f64) -> Result<Dyadic, HatchError> {
    run(|t| Dyadic::from_f64(value, t))
}

fn parameter_bits(value: Dyadic) -> (u64, u64, u64) {
    let p = run(|t| value.param(t)).unwrap();
    assert!(p.lo().is_finite() && p.nearest().is_finite() && p.hi().is_finite());
    assert!(p.lo() <= p.nearest() && p.nearest() <= p.hi());
    (p.nearest().to_bits(), p.lo().to_bits(), p.hi().to_bits())
}

#[test]
fn normalization_preserves_value_and_canonicalizes_signed_zero() {
    assert_eq!(dyadic(12, -4), dyadic(3, -2));
    assert_eq!(dyadic(-12, -4), dyadic(-3, -2));
    assert_eq!(dyadic(3, -2).parts(), (3, -2));
    for exponent in [-1074, 0, 1023] {
        assert_eq!(dyadic(0, exponent), Dyadic::ZERO);
    }
    for value in [0.0, -0.0] {
        let zero = from(value).unwrap();
        assert_eq!(zero, Dyadic::ZERO);
        assert_eq!(parameter_bits(zero), (0, 0, 0));
    }
    assert!(!Dyadic::ZERO.is_positive());
    assert!(!dyadic(-1, -1074).is_positive());
    assert!(dyadic(1, -1074).is_positive());
}

#[test]
fn coefficient_and_exponent_domains_are_checked_before_normalization() {
    for (coefficient, exponent) in [
        (i128::MIN, 0),
        (i128::MIN, -1074),
        (0, -1075),
        (2, -1075),
        (0, 1024),
        (0, i32::MIN),
        (0, i32::MAX),
        (2, 1023),
        (-2, 1023),
    ] {
        assert!(run(|t| Dyadic::from_parts(coefficient, exponent, t)).is_err());
    }
    assert_eq!(dyadic(2, -1074), dyadic(1, -1073));
    assert!(dyadic(i128::MAX, -1074).is_positive());
    assert!(!dyadic(-i128::MAX, -1074).is_positive());
    assert!(dyadic(1, 1023).is_positive());
}

#[test]
fn finite_binary64_inputs_decode_to_their_exact_stored_values() {
    // The stored binary rationals, not 1/10 or 1/5.
    for (value, coefficient, exponent) in [
        (0.1, 3_602_879_701_896_397, -55),
        (0.2, 3_602_879_701_896_397, -54),
        (0.300_000_000_000_000_04, 1_351_079_888_211_149, -52),
        (f64::from_bits(1), 1, -1074),
        (f64::MIN_POSITIVE, 1, -1022),
        (f64::MAX, (1_i128 << 53) - 1, 971),
    ] {
        assert_eq!(from(value).unwrap(), dyadic(coefficient, exponent));
        assert_eq!(from(-value).unwrap(), dyadic(-coefficient, exponent));
    }
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(from(value), Err(HatchError::Envelope));
    }
}

#[test]
fn decimal_addition_and_subtraction_keep_the_unrounded_period() {
    let a = from(0.1).unwrap();
    let b = from(0.2).unwrap();
    run(|t| {
        let sum = a.add(b, t).unwrap();
        assert_eq!(sum, dyadic(10_808_639_105_689_191, -55));
        assert_eq!(sum.sub(a, t).unwrap(), b);
        assert_eq!(sum.sub(b, t).unwrap(), a);
        assert_eq!(sum.sub(sum, t).unwrap(), Dyadic::ZERO);
        let rounded = Dyadic::from_f64(0.300_000_000_000_000_04, t).unwrap();
        assert_eq!(rounded.sub(sum, t).unwrap(), dyadic(1, -55));
    });
}

#[test]
fn large_member_and_cycle_products_cancel_as_integers() {
    run(|t| {
        let phase = dyadic(99_999, 0).mul_index(1_000_000_000_001, t).unwrap();
        assert_eq!(phase, dyadic(99_999_000_000_099_999, 0));
        let cycle = dyadic(100, 0).mul_index(-999_990_000_001_000, t).unwrap();
        let start = phase.add(cycle, t).unwrap();
        assert_eq!(start, dyadic(-1, 0));
        assert_eq!(start.add(dyadic(1, 0), t).unwrap(), Dyadic::ZERO);
    });
}

#[test]
fn integer_multiplication_keeps_full_signed_index_precision() {
    run(|t| {
        assert_eq!(dyadic(3, -3).mul_index(-4, t).unwrap(), dyadic(-3, -1));
        assert_eq!(
            dyadic(1, -63).mul_index(i64::MIN, t).unwrap(),
            dyadic(-1, 0)
        );
        assert_eq!(
            dyadic(1, 0).mul_index(i64::MAX, t).unwrap(),
            dyadic(i128::from(i64::MAX), 0)
        );
        assert_eq!(Dyadic::ZERO.mul_index(i64::MIN, t).unwrap(), Dyadic::ZERO);
        assert_eq!(
            dyadic(i128::MAX, 1023).mul_index(0, t).unwrap(),
            Dyadic::ZERO
        );
        assert!(dyadic(1, 1023).mul_index(2, t).is_err());
    });
}

#[test]
fn signed_floor_returns_the_mathematical_quotient_and_remainder() {
    for (n, e, p, pe, quotient, remainder, re) in [
        (-9, -3, 3, -3, -3, 0, 0),
        (-5, -2, 3, -3, -4, 1, -2),
        (-1, 0, 3, 0, -1, 2, 0),
        (5, -2, 3, -3, 3, 1, -3),
        (0, 0, 3, -3, 0, 0, 0),
    ] {
        run(|t| {
            let numerator = dyadic(n, e);
            let denominator = dyadic(p, pe);
            assert_eq!(
                numerator.floor_ratio(denominator, t).unwrap(),
                i128::from(quotient)
            );
            let multiple = denominator.mul_index(quotient, t).unwrap();
            assert_eq!(numerator.sub(multiple, t).unwrap(), dyadic(remainder, re));
        });
    }
}

#[test]
fn signed_floor_distinguishes_values_that_all_round_to_minus_three() {
    let scale = 1_i128 << 54;
    for (coefficient, quotient, remainder) in [
        (-(3 * scale + 1), -4, scale - 1),
        (-3 * scale, -3, 0),
        (-(3 * scale - 1), -3, 1),
    ] {
        let numerator = dyadic(coefficient, -54);
        assert_eq!(parameter_bits(numerator).0, (-3.0_f64).to_bits());
        run(|t| {
            assert_eq!(
                numerator.floor_ratio(dyadic(1, 0), t).unwrap(),
                i128::from(quotient)
            );
            assert_eq!(
                numerator.sub(dyadic(i128::from(quotient), 0), t).unwrap(),
                dyadic(remainder, -54)
            );
        });
    }
}

#[test]
fn exact_floor_is_separate_from_generator_cycle_index_admission() {
    let bound = 1_i128 << 52;
    run(|t| {
        assert_eq!(
            dyadic(-(3 * bound - 2), 0)
                .floor_ratio(dyadic(3, 0), t)
                .unwrap(),
            -bound
        );
        assert_eq!(
            dyadic(-(3 * bound + 1), 0)
                .floor_ratio(dyadic(3, 0), t)
                .unwrap(),
            -bound - 1
        );
    });
}

#[test]
fn floor_rejects_nonpositive_divisors_even_for_a_zero_numerator() {
    for numerator in [Dyadic::ZERO, dyadic(-1, 0), dyadic(1, 0)] {
        for divisor in [Dyadic::ZERO, dyadic(-1, 0), dyadic(-1, -1074)] {
            assert!(run(|t| numerator.floor_ratio(divisor, t)).is_err());
        }
    }
    assert_eq!(
        run(|t| Dyadic::ZERO.floor_ratio(dyadic(1, -1074), t)),
        Ok(0)
    );
}

fn next(x: f64, steps: i64) -> u64 {
    let mut v = x;
    for _ in 0..steps.unsigned_abs() {
        v = if steps > 0 {
            v.next_up()
        } else {
            v.next_down()
        };
    }
    v.to_bits()
}

#[test]
fn nearest_even_ties_and_binade_carries_have_tight_signed_enclosures() {
    let two53 = 1_i128 << 53;
    let two54 = 1_i128 << 54;
    // (nearest, lower, upper): negative rows reverse the neighbours; carrying to 2 crosses a
    // binade.
    for (n, expected) in [
        (two53 + 1, (next(1.0, 0), next(1.0, 0), next(1.0, 1))),
        (two53 + 3, (next(1.0, 2), next(1.0, 1), next(1.0, 2))),
        (-(two53 + 1), (next(-1.0, 0), next(-1.0, -1), next(-1.0, 0))),
        (
            -(two53 + 3),
            (next(-1.0, -2), next(-1.0, -2), next(-1.0, -1)),
        ),
        (two54 - 1, (next(2.0, 0), next(2.0, -1), next(2.0, 0))),
        (-(two54 - 1), (next(-2.0, 0), next(-2.0, 0), next(-2.0, 1))),
    ] {
        assert_eq!(parameter_bits(dyadic(n, -53)), expected, "coefficient {n}");
    }
}

#[test]
fn values_on_both_sides_of_a_tie_choose_the_nearest_neighbour() {
    let two54 = 1_i128 << 54;
    for (n, expected) in [
        (two54 + 1, (next(1.0, 0), next(1.0, 0), next(1.0, 1))),
        (two54 + 3, (next(1.0, 1), next(1.0, 0), next(1.0, 1))),
        (-(two54 + 1), (next(-1.0, 0), next(-1.0, -1), next(-1.0, 0))),
        (
            -(two54 + 3),
            (next(-1.0, -1), next(-1.0, -1), next(-1.0, 0)),
        ),
    ] {
        assert_eq!(parameter_bits(dyadic(n, -54)), expected, "coefficient {n}");
    }
}

#[test]
fn subnormal_and_normal_boundary_values_are_exact_points() {
    for (n, e, value) in [
        (1, -1074, f64::from_bits(1)),
        ((1_i128 << 52) - 1, -1074, f64::MIN_POSITIVE.next_down()),
        (1, -1022, f64::MIN_POSITIVE),
        ((1_i128 << 52) + 1, -1074, f64::MIN_POSITIVE.next_up()),
        ((1_i128 << 53) - 1, 971, f64::MAX),
    ] {
        let p = value.to_bits();
        let m = (-value).to_bits();
        assert_eq!(parameter_bits(dyadic(n, e)), (p, p, p));
        assert_eq!(parameter_bits(dyadic(-n, e)), (m, m, m));
    }
}

#[test]
fn finite_output_requires_both_bounds_even_when_nearest_would_be_finite() {
    // MAX = (2^55 - 4) 2^969. The first is a quarter ulp above MAX and rounds to it, but its
    // upper neighbour is infinite; the second is the overflow tie; the third is past the
    // finite binades.
    for (n, e) in [
        ((1_i128 << 55) - 3, 969),
        ((1_i128 << 54) - 1, 970),
        (3, 1023),
    ] {
        assert!(run(|t| dyadic(n, e).param(t)).is_err());
        assert!(run(|t| dyadic(-n, e).param(t)).is_err());
    }
}

#[test]
fn alignment_capacity_accepts_126_bits_and_rejects_127_bits() {
    run(|t| {
        let one = dyadic(1, 0);
        let small = dyadic(1, -126);
        let sum = one.add(small, t).unwrap();
        assert_eq!(sum, dyadic((1_i128 << 126) + 1, -126));
        assert_eq!(sum.sub(one, t).unwrap(), small);
        assert!(one.add(dyadic(1, -127), t).is_err());
        assert!(one.add(dyadic(1, -1074), t).is_err());
        // The envelope is bounded even when the floor would be small.
        assert!(dyadic(1, -1074).floor_ratio(one, t).is_err());
    });
}

#[test]
fn fitting_shift_counts_do_not_allow_value_bits_to_be_discarded() {
    run(|t| {
        // A shift of 126 is a legal count, but 3 * 2^126 exceeds i128::MAX.
        assert!(dyadic(3, 0).add(dyadic(1, -126), t).is_err());
        assert!(dyadic(-3, 0).sub(dyadic(1, -126), t).is_err());
        assert!(dyadic(3, 0).floor_ratio(dyadic(1, -126), t).is_err());
    });
}

#[test]
fn overflowing_sums_and_raw_minimum_are_not_rescued_by_normalization() {
    run(|t| {
        assert!(dyadic(i128::MAX, -126).add(dyadic(1, -125), t).is_err());
        assert!(dyadic(-i128::MAX, -126).sub(dyadic(1, -125), t).is_err());
        assert!(dyadic(-i128::MAX, 0).sub(dyadic(1, 0), t).is_err());
        assert!(dyadic(i128::MAX, 0).add(dyadic(1, 0), t).is_err());
    });
}

#[test]
fn multiplication_refuses_overflow_but_accepts_a_fitting_product() {
    run(|t| {
        assert!(dyadic((1_i128 << 126) + 1, -126).mul_index(3, t).is_err());
        assert!(
            dyadic(-((1_i128 << 126) + 1), -126)
                .mul_index(3, t)
                .is_err()
        );
        let coefficient = (1_i128 << 125) - 1;
        assert_eq!(
            dyadic(coefficient, -125).mul_index(3, t).unwrap(),
            dyadic(3 * coefficient, -125)
        );
    });
}

fn assert_work_cost(cost: u64, operation: impl Fn(&mut Tally<'_>) -> Outcome) {
    let exhausted = |limit| Err(HatchError::Exhausted(Exhausted { limit }));
    assert_eq!(with(cost - 1, &operation).0, exhausted(cost - 1));
    let (r, mut budget) = with(cost, &operation);
    assert_eq!(r, Ok(()));
    assert_eq!(budget.charge(1), Err(Exhausted { limit: cost }));
}

#[test]
fn every_numeric_operation_obeys_its_fixed_work_charge() {
    let one = dyadic(1, 0);
    assert_work_cost(2, |t| Dyadic::from_parts(1, 0, t).map(|_| ()));
    assert_work_cost(2, |t| Dyadic::from_f64(0.1, t).map(|_| ()));
    assert_work_cost(4, |t| one.add(one, t).map(|_| ()));
    assert_work_cost(4, |t| one.sub(one, t).map(|_| ()));
    assert_work_cost(4, |t| one.mul_index(0, t).map(|_| ()));
    assert_work_cost(4, |t| Dyadic::ZERO.floor_ratio(one, t).map(|_| ()));
    assert_work_cost(4, |t| Dyadic::ZERO.param(t).map(|_| ()));
}

#[test]
fn failed_numeric_operations_still_consume_the_shared_work_budget() {
    let ((), mut budget) = with(16, |t| {
        assert_eq!(
            Dyadic::from_parts(i128::MIN, 0, t),
            Err(HatchError::Envelope)
        );
        assert_eq!(
            Dyadic::from_f64(f64::INFINITY, t),
            Err(HatchError::Envelope)
        );
        assert_eq!(
            dyadic(1, 0).add(dyadic(1, -127), t),
            Err(HatchError::Envelope)
        );
        assert_eq!(
            Dyadic::ZERO.floor_ratio(Dyadic::ZERO, t),
            Err(HatchError::Envelope)
        );
        assert_eq!(
            dyadic(3, 1023).param(t).map(|_| ()),
            Err(HatchError::Envelope)
        );
    });
    assert_eq!(budget.charge(1), Err(Exhausted { limit: 16 }));
}
