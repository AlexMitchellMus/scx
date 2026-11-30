// Written for solidcorex. Apache-2.0.
//! Truth tests for NURBS curve splits and derivative reads on hostile knots and scales
//! (research 81 §37, TP-nurbs-b; 02 §8.5). Every expected value is a closed form or an
//! invariant; none is read from the pin or from an earlier run of scx:
//!
//! - a split at, or inside, a first span of length `1e-300` gives two pieces that are the
//!   curve on each side, or a typed refusal: never a panic or a wrong piece;
//! - a cubic's derivatives past its degree are zero on both sides of a knot, and at a simple
//!   knot the derivatives below the degree agree from both sides (the curve is `C^(p-1)`
//!   there) while the point is the curve's point;
//! - the interval enclosure of a parabola's second derivative over its whole domain holds the
//!   closed form `2 (P0 - 2 P1 + P2) / l^2` at every scale of `l`, including where that value
//!   underflows, and with control points near the largest double.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_num::interval::Ivl;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

fn close(p: [f64; 3], q: [f64; 3], tol: f64) -> bool {
    p.iter().zip(q).all(|(a, b)| (a - b).abs() <= tol)
}

/// A cubic with a first interior knot at `1e-300` (the pin's fuzz case, where upstream wrote
/// past its knot array): split at that knot and inside its span, each piece is the curve over
/// its own interval at its ends and inside, or the split is refused with a typed error.
#[test]
fn a_split_beside_a_tiny_span_gives_the_curve_or_a_refusal() {
    let points: Vec<[f64; 3]> = (0..6)
        .map(|i| {
            let x = 1.5 * f64::from(i);
            [x, (x * 0.7).sin(), 0.1 * x * x]
        })
        .collect();
    let knots =
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1e-300, 6.0, 9.0, 9.0, 9.0, 9.0]).unwrap();
    let c = NurbsCurve::new(knots, points, None).unwrap();
    let tol = 1e-12 * 100.0;
    let mut split = 0;
    for at in [1e-300, 5e-301, 3.0] {
        let Ok((left, right)) = c.split(at) else {
            continue;
        };
        split += 1;
        assert_eq!(left.domain().min(), 0.0);
        assert_eq!(left.domain().max(), at);
        assert_eq!(right.domain().min(), at);
        assert_eq!(right.domain().max(), 9.0);
        for u in [0.0, at * 0.5, at] {
            let want = c.point(u, Approach::Below).unwrap();
            let got = left.point(u, Approach::Below).unwrap();
            assert!(
                close(got, want, tol),
                "left of {at} at {u}: {got:?} {want:?}"
            );
        }
        for u in [at, 1.0, 4.5, 6.0, 9.0] {
            if u < at {
                continue;
            }
            let want = c.point(u, Approach::Above).unwrap();
            let got = right.point(u, Approach::Above).unwrap();
            assert!(
                close(got, want, tol),
                "right of {at} at {u}: {got:?} {want:?}"
            );
        }
    }
    // The split well inside the domain is an ordinary one.
    assert!(split >= 1);
}

/// A cubic on knots `[0^4, 1/3, 2/3, 1^4]`: at `u = 1/3`, read from below and from above, the
/// fourth derivative is zero, the point and the first two derivatives agree (the curve is `C^2`
/// at a simple knot of a cubic), and the point is the curve's point.
#[test]
fn derivatives_at_a_knot_past_the_degree_are_zero_and_below_it_agree() {
    let knots = KnotVector::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0, 1.0, 1.0],
    )
    .unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.5],
        [2.0, -1.0, 1.0],
        [3.0, 3.0, -0.5],
        [4.0, 0.0, 2.0],
        [5.0, 1.0, 0.0],
    ];
    let c = NurbsCurve::new(knots, points, None).unwrap();
    let u = 1.0 / 3.0;
    let below = c.derivs::<5>(u, Approach::Below).unwrap();
    let above = c.derivs::<5>(u, Approach::Above).unwrap();
    assert_eq!(below[4], [0.0; 3]);
    assert_eq!(above[4], [0.0; 3]);
    for k in 0..3 {
        let scale = 1.0 + below[k].iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        assert!(
            close(below[k], above[k], 1e-12 * scale),
            "derivative {k}: {:?} {:?}",
            below[k],
            above[k]
        );
    }
    assert_eq!(below[0], c.point(u, Approach::Below).unwrap());
    assert_eq!(above[0], c.point(u, Approach::Above).unwrap());
}

fn holds(i: Ivl, x: f64) -> bool {
    i.lo <= x && x <= i.hi
}

/// The quadratic Bezier with control points `P0, P1, P2` on `[0, l]` has the constant second
/// derivative `2 (P0 - 2 P1 + P2) / l^2`. Its enclosure over the whole domain holds that value:
/// `-4` in y at `l = 1`, `-4e-120` at `l = 1e60`, a value below the smallest double at
/// `l = 1e200` (so the enclosure must reach below zero and up to zero), and `-4e300` in x for
/// control points near the largest double, whose intermediate sums overflow.
#[test]
fn the_second_derivative_enclosure_holds_the_parabola_at_every_scale() {
    let parabola = |l: f64, x: [f64; 3]| {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, l, l, l]).unwrap();
        let points = vec![[x[0], 0.0, 0.0], [x[1], 1.0, 0.0], [x[2], 0.0, 0.0]];
        NurbsCurve::new(knots, points, None).unwrap()
    };
    let second = |c: &NurbsCurve<3>, l: f64| {
        let (_, d) = c.jet_over::<Ivl, 2>(Ivl::new(0.0, l), Approach::Above);
        d[1]
    };
    for l in [1.0, 1e60] {
        let d = second(&parabola(l, [0.0, 1.0, 2.0]), l);
        let want = -4.0 / (l * l);
        assert!(holds(d[0], 0.0), "x at {l}: {:?}", d[0]);
        assert!(holds(d[1], want), "y at {l}: {:?} vs {want}", d[1]);
        assert!(holds(d[2], 0.0), "z at {l}: {:?}", d[2]);
    }
    let d = second(&parabola(1e200, [0.0, 1.0, 2.0]), 1e200);
    assert!(d[1].lo < 0.0 && d[1].hi >= 0.0, "y at 1e200: {:?}", d[1]);
    let d = second(&parabola(1.0, [-1e308, 1e300, 1e308]), 1.0);
    assert!(holds(d[0], -4e300), "x near the largest double: {:?}", d[0]);
    assert!(holds(d[1], -4.0), "y beside it: {:?}", d[1]);
}
