// Written for solidcorex. Apache-2.0.
//! Truth tests for upstream fixes met while moving the pin (research 80, PM1). Every expected
//! value is a closed form; none is read from the pin or from an earlier run of scx.

#![allow(missing_docs, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve};

/// An unclamped quadratic on `[0, 0.1, 0.2, 0.5, 0.8, 0.9, 1]` has the domain `[U[2], U[4]]` =
/// `[0.2, 0.8]`, and both domain ends are curve points. At `U[2]` the nonzero basis values are
/// `3/4` and `1/4` on `P0`, `P1`; at `U[4]` they are `1/4` and `3/4` on `P2`, `P3`. Rational:
/// multiply by the weights and divide by their sum. (solidcore #21906 made its point evaluator
/// accept these ends; scx's span lookup already covers the closed domain.)
#[test]
fn unclamped_curve_evaluates_both_inner_domain_ends() {
    let knots = || KnotVector::new(2, vec![0.0, 0.1, 0.2, 0.5, 0.8, 0.9, 1.0]).unwrap();
    let points = vec![[0.1, 0.2], [0.5, 0.9], [0.9, 0.3], [0.6, 0.1]];
    let cases = [
        (None, [[0.2, 0.375], [0.675, 0.15]]),
        (
            Some(vec![2.0, 1.0, 3.0, 1.0]),
            [[11.0 / 70.0, 0.3], [0.75, 0.2]],
        ),
    ];
    for (weights, expected) in cases {
        let curve = NurbsCurve::new(knots(), points.clone(), weights).unwrap();
        let domain = curve.domain();
        assert_eq!((domain.min(), domain.max()), (0.2, 0.8));
        for (u, want) in [0.2, 0.8].into_iter().zip(expected) {
            for side in [Approach::Below, Approach::Above] {
                let got = curve.point(u, side).unwrap();
                let err = (got[0] - want[0]).abs().max((got[1] - want[1]).abs());
                assert!(err < 1e-12, "{u} {side:?}: {got:?} vs {want:?}");
            }
        }
        assert!(curve.point(0.5, Approach::Above).is_ok());
    }
}
