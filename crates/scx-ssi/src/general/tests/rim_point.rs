// Written for solidcorex. Apache-2.0.
//! A point where a side meets the other patch: the start of a curve, or only a touch (row
//! PF693). Sheets `z = p(x, y)` of degree 2 over a floor, asked at the origin, where each
//! sheet's side `x = 0` is, in both orders, in place and turned.

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_surface::Contact;

use super::super::loops::Side;
use super::super::rim_point::only_touches;
use super::super::rims::RimPoint;
use super::mm;
use super::rims::{Patch, TOL, floor, frames, line, patch};

/// `x` at its control value `i` over `r`, and `x^2`.
fn powers([a, b]: [f64; 2], i: usize) -> (f64, f64) {
    (line([a, b], i), [a * a, a * b, b * b][i])
}

/// Whether `sheet` over a floor of height 0 only touches it at the origin, its parameters `at`.
fn touches(make: impl Fn(&Frame) -> Patch, at: [f64; 2]) -> bool {
    let mut found = Vec::new();
    for f in frames() {
        let (s, fl) = (make(&f), floor(&f, [-5.0, 5.0], [-5.0, 5.0], 0.0));
        let uv = [Point2::new(at[0], at[1]), Point2::new(0.0, 0.0)];
        for order in [0, 1] {
            let (mut pair, mut uv) = ([&s, &fl], uv);
            if order == 1 {
                pair.reverse();
                uv.reverse();
            }
            let p = RimPoint {
                on: (order, Side::ULow),
                t: 0.0,
                point: f.origin(),
                uv,
                gap: mm(0.0),
                on_both: false,
                contact: Contact::Tangent,
            };
            let ([a, b], mut budget) = (pair, Budget::unlimited());
            let got = only_touches(
                [&a.0, &b.0],
                [&a.1, &b.1],
                &p,
                TOL,
                &mut budget,
                &Stop::new(),
            );
            found.push(got.ok().unwrap());
        }
    }
    assert!(found.iter().all(|&x| x == found[0]), "{found:?}");
    found[0]
}

#[test]
fn a_touch_is_told_from_the_start_of_a_curve() {
    let (half, corner) = ([-1.0, 1.0], [0.0, 1.0]);
    // The range of `y`, the factors of `x`, `y`, `x^2`, `x y` and `y^2`, and the answer.
    for (y, c, want) in [
        // The normals differ: the side opens away from the floor, and it does not.
        (half, [2.0, 0.0, 0.0, 0.0, 1.0], true),
        (half, [2.0, 0.0, 0.0, 0.0, -1.0], false),
        (half, [-2.0, 0.0, 0.0, 0.0, 1.0], false),
        // The side goes through the floor; from a corner the curve leaves the sheet both ways.
        (half, [1.0, 1.0, 0.0, 0.0, 0.0], false),
        (corner, [1.0, 1.0, 0.0, 0.0, 0.0], true),
        (corner, [1.0, -1.0, 0.0, 0.0, 0.0], false),
        // One tangent plane: a bowl, a trough along the side, across it, and one a corner is
        // outside of, and a saddle.
        (half, [0.0, 0.0, 1.0, 0.0, 1.0], true),
        (half, [0.0, 0.0, 1.0, 0.0, 0.0], false),
        (half, [0.0, 0.0, 0.0, 0.0, 1.0], false),
        (corner, [0.0, 0.0, 1.0, 2.0, 1.0], true),
        (corner, [0.0, 0.0, 1.0, -2.0, 1.0], false),
        (half, [0.0, 0.0, 1.0, 0.0, -1.0], false),
        (half, [0.0, 0.0, 0.0, 0.0, 0.0], false),
    ] {
        let got = touches(
            |f| {
                patch(f, [0.0, 1.0], y, |i, j| {
                    let ((x, xx), (y, yy)) = (powers([0.0, 1.0], i), powers(y, j));
                    let z = c[0] * x + c[1] * y + c[2] * xx + c[3] * x * y + c[4] * yy;
                    [x, y, z]
                })
            },
            [0.0, 0.0],
        );
        assert_eq!(got, want, "{y:?} {c:?}");
    }
}

/// The first sheet above folded over, so its two sides are one seam: never read as a touch.
#[test]
fn a_seam_is_a_start() {
    let folded = |f: &Frame| {
        patch(f, [0.0, 1.0], [-1.0, 1.0], |i, j| {
            let x = [0.0, 0.5, 0.0][i];
            let (y, yy) = powers([-1.0, 1.0], j);
            [x, y, 2.0 * x + yy]
        })
    };
    assert!(!touches(folded, [0.0, 0.0]));
}
