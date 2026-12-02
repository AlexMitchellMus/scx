// Written for solidcorex. Apache-2.0.
//! Truth tests for upstream fixes met while moving the pin (research 80, PM1). Every
//! coefficient below is an exact binary fraction, so each polynomial and its roots are exact;
//! none is read from the pin or from an earlier run of scx.

#![allow(missing_docs, clippy::indexing_slicing)]

use scx_algo::polynomial::{solve_cubic, solve_quartic};
use scx_num::math::EFF_ZERO;

fn close(actual: &[f64], expected: &[f64], tol: f64) -> bool {
    actual.len() == expected.len()
        && actual
            .iter()
            .zip(expected)
            .all(|(a, e)| (a - e).abs() <= tol * e.abs().max(1.0))
}

/// `(x - 20.25)^2 (x - 20.4375)`: a double root shifted away from zero, whose depressed form
/// has a discriminant near zero from cancellation. Two distinct roots, the double one once.
/// (solidcore #22595 fixed its closed form splitting or dropping roots here.)
#[test]
fn shifted_double_root_cubic_is_not_split() {
    let c = [-2_145_447.0 / 256.0, 39609.0 / 32.0, -975.0 / 16.0, 1.0];
    let roots = solve_cubic(&c, EFF_ZERO);
    assert!(close(&roots, &[20.25, 20.4375], 1e-9), "{roots:?}");
}

/// `(x + 11/16)(x - 1/128)(x - 1/32)(x - 3/64)`: three nearby simple roots, all kept.
#[test]
fn quartic_keeps_three_nearby_simple_roots() {
    let c = [
        -33.0 / 4_194_304.0,
        371.0 / 262_144.0,
        -467.0 / 8192.0,
        77.0 / 128.0,
        1.0,
    ];
    let roots = solve_quartic(&c, EFF_ZERO);
    let expected = [-11.0 / 16.0, 1.0 / 128.0, 1.0 / 32.0, 3.0 / 64.0];
    assert!(close(&roots, &expected, 1e-10), "{roots:?}");
}
