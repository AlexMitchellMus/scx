// Written for solidcorex. Apache-2.0.
//! A march whose last step lands a rounding short of the extent's edge ends on that edge (row
//! PF693).

use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length};

use super::super::{Ends, intersect};
use super::rim_curves::sheet;
use super::rims::{TOL, floor, frames, res};

/// `z = y^2 (3 - y)` over `y` in `1.6..4` crosses the floor along `y = 3`, ten long: five steps of
/// the longest length. Where they sum to a rounding less than the sheet's width there is no room
/// for a sixth, and the march refused a plain crossing.
#[test]
fn a_step_that_lands_short_of_the_edge_ends_on_it() {
    // The Bézier values over `a..b` of `3 y^2 - y^3`, from its polar form.
    let polar = |p: f64, q: f64, r: f64| p * q + q * r + r * p - p * q * r;
    let (a, b) = (1.6, 4.0);
    let z = [
        polar(a, a, a),
        polar(a, a, b),
        polar(a, b, b),
        polar(b, b, b),
    ];
    for f in frames() {
        for lean in [0.0, 0.1, 0.2, 0.25, 0.3, 0.7] {
            let s = sheet(&f, [0.0, 10.0], [a, b], lean, &z);
            let fl = floor(&f, [-1.0, 19.0], [-4.0, 6.0], 0.0);
            for (a, b) in [(&s, &fl), (&fl, &s)] {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let t = intersect(
                    &a.0,
                    &a.1,
                    &b.0,
                    &b.1,
                    [Accuracy::ZERO; 2],
                    res(),
                    Length::from_mm(TOL),
                    &mut budget,
                    &stop,
                )
                .unwrap_or_else(|e| panic!("{lean} {e:?}"));
                assert_eq!(t.branches.len(), 1, "{lean}");
                assert!(matches!(t.branches[0].ends, Ends::Open { .. }));
            }
        }
    }
}
