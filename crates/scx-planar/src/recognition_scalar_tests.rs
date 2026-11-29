// Written for solidcorex. Apache-2.0.
//! The double-double `EllipseScalar` and the weight cells (research 79 DX3, DX8's deferred
//! tests): exact dyadic residuals are kept, quotients and roots are certified, uncertainty and
//! subnormal underflow are refused or enclosed, and a stored weight's rounding cell is
//! asymmetric about a power of two. Judged against closed forms.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic
)]

use scx_num::fmath::powi;

use super::{EllipseScalar as Number, ellipse_local_resolution};

fn number(x: f64) -> Number {
    Number::exact(x).expect("a finite fixture")
}

#[test]
fn exact_dyadic_residuals_are_retained() {
    let large = powi(2.0, 53);
    let sum = number(large).plus(number(1.0)).expect("a finite sum");
    assert_eq!((sum.hi, sum.lo, sum.radius), (large, 1.0, 0.0));
    let cancellation = sum.minus(number(large)).expect("exact cancellation");
    assert_eq!(
        (cancellation.hi, cancellation.lo, cancellation.radius),
        (1.0, 0.0, 0.0)
    );
    let e = powi(2.0, -27);
    let product = number(1.0 + e)
        .times(number(1.0 - e))
        .expect("a finite product");
    // (1 + 2^-27)(1 - 2^-27) = 1 - 2^-54: the low term cannot be discarded.
    assert_eq!((product.hi, product.lo), (1.0, -e * e));
    assert!(product.radius < powi(2.0, -100));
    let third = powi(2.0, -108);
    let three_terms = number(1.0)
        .plus(number(powi(2.0, -54)))
        .expect("a pair")
        .plus(number(third))
        .expect("three terms");
    assert!(
        three_terms.radius >= third,
        "a discarded third component stays in the radius"
    );
}

#[test]
fn quotients_and_roots_are_certified() {
    let dyadic = number(1.0)
        .plus(number(powi(2.0, -53)))
        .expect("an exact two-term numerator");
    let quotient = dyadic.divided_by(number(2.0)).expect("a dyadic quotient");
    assert_eq!((quotient.hi, quotient.lo), (0.5, powi(2.0, -54)));
    assert!(quotient.radius < powi(2.0, -100));
    let third = number(1.0).divided_by(number(3.0)).expect("one third");
    let correction = third
        .minus(number(1.0 / 3.0))
        .expect("the correction is retained");
    // The exact correction is 1 / (3 * 2^54), strictly between these independent dyadics.
    assert_eq!(
        correction
            .minus(number(powi(2.0, -56)))
            .expect("lower")
            .sign(),
        Some(1)
    );
    assert_eq!(
        number(powi(2.0, -55))
            .minus(correction)
            .expect("upper")
            .sign(),
        Some(1)
    );
    assert!(third.radius < powi(2.0, -100));
    let e = powi(2.0, -27);
    let square = number(1.0 + 2.0 * e)
        .plus(number(e * e))
        .expect("(1 + e)^2 exactly");
    let root = square
        .square_root()
        .expect("a positive exact-dyadic square");
    assert!(
        root.minus(number(1.0 + e))
            .expect("compared with the analytic root")
            .fits(powi(2.0, -100))
    );
}

#[test]
fn uncertainty_is_refused_and_subnormal_bounds_are_kept() {
    for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(Number::exact(invalid).is_none());
    }
    assert!(number(f64::MAX).plus(number(f64::MAX)).is_none());
    assert!(number(f64::MAX).times(number(2.0)).is_none());
    assert!(number(1.0).divided_by(number(0.0)).is_none());
    assert!(number(-1.0).square_root().is_none());
    assert!(number(0.0).square_root().is_none());
    let minimum = f64::from_bits(1);
    let underflow = number(minimum)
        .times(number(0.5))
        .expect("half a minimum subnormal is enclosed");
    assert_eq!((underflow.hi, underflow.lo), (0.0, 0.0));
    assert!(underflow.radius >= minimum);
    assert!(!underflow.fits(0.0));
    assert_eq!(underflow.sign(), None);
    let radius = powi(2.0, -53);
    assert!(number(radius).fits(radius));
    assert!(!number(radius.next_up()).fits(radius));
    let uncertain = Number {
        hi: 0.0,
        lo: 0.0,
        radius: 2.0 * radius,
    };
    assert!(
        !uncertain.fits(radius),
        "meeting the cell does not prove inclusion"
    );
    assert!(number(1.0).divided_by(uncertain).is_none());
}

#[test]
fn weight_cells_are_asymmetric_and_the_local_extent_does_not_round_up() {
    let centre = number(0.5);
    let lower_midpoint = centre
        .minus(number(powi(2.0, -55)))
        .expect("the lower midpoint");
    let upper_midpoint = centre
        .plus(number(powi(2.0, -54)))
        .expect("the upper midpoint");
    assert_eq!(lower_midpoint.rounds_to(0.5), Some(false));
    assert_eq!(upper_midpoint.rounds_to(0.5), Some(false));
    assert_eq!(
        centre.minus(number(powi(2.0, -56))).unwrap().rounds_to(0.5),
        Some(true)
    );
    assert_eq!(
        centre.plus(number(powi(2.0, -55))).unwrap().rounds_to(0.5),
        Some(true)
    );
    assert_eq!(
        centre
            .minus(number(3.0 * powi(2.0, -56)))
            .unwrap()
            .rounds_to(0.5),
        Some(false)
    );
    let local = powi(2.0, -52);
    let c = powi(2.0, 52);
    assert_eq!(ellipse_local_resolution(-4.0, 4.0), Some(local));
    assert_eq!(ellipse_local_resolution(c - 4.0, c + 4.0), Some(local));
    assert_eq!(
        ellipse_local_resolution(-4.0, 4.0_f64.next_down()),
        Some(local),
        "a rounded extent must not select a larger binade"
    );
    assert!(ellipse_local_resolution(0.0, f64::from_bits(1)).is_none());
    assert!(ellipse_local_resolution(-f64::MAX, f64::MAX).is_none());
    assert!(ellipse_local_resolution(1.0, 1.0).is_none());
}
