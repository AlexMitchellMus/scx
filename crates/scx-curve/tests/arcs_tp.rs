// Written for solidcorex. Apache-2.0.
//! The rational form of an angle direction's arcs (`Arcs::bezier`; research 81, TP-nurbs-a;
//! 02 §8.5): over any interval the knots and weights give a rational quadratic whose every
//! point is on the unit circle, at the angle the direction gives that parameter, and a full
//! turn closes. Every expected value is a closed form; none is read from the pin.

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

use scx_curve::arcs::Arcs;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

fn nurbs(arcs: Arcs, lo: f64, hi: f64) -> NurbsCurve<2> {
    let (knots, ctrl) = arcs.bezier(lo, hi);
    let pts = ctrl.iter().map(|&(x, y, _)| [x, y]).collect();
    let w = ctrl.iter().map(|&(_, _, w)| w).collect();
    NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, Some(w)).unwrap()
}

/// Whole turns, partial arcs inside one arc, across breaks and nearly a turn: each point of the
/// curve is on the unit circle and at the angle of its parameter; the knots start and end at the
/// interval, the end control points are the circle's at the ends; a full turn closes.
#[test]
fn the_rational_form_of_the_arcs_is_the_unit_circle_at_each_angle() {
    let tau = core::f64::consts::TAU;
    for period in [tau, 1.0, 7.3] {
        let arcs = Arcs::turn(period);
        for (lo, hi) in [
            (0.0, period),
            (0.0, 0.2 * period),
            (0.3 * period, 0.9 * period),
            (0.1 * period, 0.2 * period),
            (0.26 * period, 0.74 * period),
            (0.9 * period, period),
            (0.0, 0.001 * period),
        ] {
            let c = nurbs(arcs, lo, hi);
            assert_eq!((c.domain().min(), c.domain().max()), (lo, hi));
            for i in 0..=80 {
                let t = lo + (hi - lo) * f64::from(i) / 80.0;
                let p = c.point(t, Approach::Above).unwrap();
                assert!(
                    (p[0] * p[0] + p[1] * p[1] - 1.0).abs() < 1e-14,
                    "{t}: {p:?}"
                );
                let phi = arcs.angle(t);
                assert!(
                    (p[0] - phi.cos()).abs() < 1e-13 && (p[1] - phi.sin()).abs() < 1e-13,
                    "period {period} {t}: {p:?} against angle {phi}"
                );
            }
        }
        // a full turn closes, and passes through the four axis points
        let full = nurbs(arcs, 0.0, period);
        let (a, b) = (full.points()[0], *full.points().last().unwrap());
        assert!((a[0] - 1.0).abs() < 1e-15 && a[1].abs() < 1e-15);
        assert!((a[0] - b[0]).abs() < 1e-15 && (a[1] - b[1]).abs() < 1e-15);
        for (q, want) in [(0.25, [0.0, 1.0]), (0.5, [-1.0, 0.0]), (0.75, [0.0, -1.0])] {
            let p = full.point(q * period, Approach::Above).unwrap();
            assert!(
                (p[0] - want[0]).abs() < 1e-14 && (p[1] - want[1]).abs() < 1e-14,
                "{q}: {p:?}"
            );
        }
        // every weight is positive
        assert!(full.weights().unwrap().iter().all(|&w| w > 0.0));
    }
}
