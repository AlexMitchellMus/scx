// Written for solidcorex. Apache-2.0.
//! The nearest point of a degree-1 NURBS curve (a polyline, rational or not) over an
//! interval, in closed form (BL45h). Every expectation is worked by hand:
//!
//! - an L of two legs whose knots are arc length, so a foot's parameter is its distance
//!   along the polyline;
//! - one rational segment with weights 1 and 3, whose point at `s` is `x = 12 s / (1 + 2 s)`
//!   along a 4 mm segment, so the foot at `x` is `s = x / (12 - 2 x)`;
//! - the same, a long way from the origin, and a query on the segment.
//!
//! [`Curve::invert`] and [`Curve::invert_within`] give the same foot, and the closed form
//! takes no budget.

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

use std::sync::Arc;

use scx_curve::{Curve, Inversion};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

/// (0, 0, 0) to (2, 0, 0) to (2, 3, 0), knots at arc length 0, 2, 5.
fn ell() -> Curve {
    let k = KnotVector::new(1, vec![0.0, 0.0, 2.0, 5.0, 5.0]).unwrap();
    let pts = vec![[0.0; 3], [2.0, 0.0, 0.0], [2.0, 3.0, 0.0]];
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
}

/// (o, o, o) to (o + 4, o, o) with weights 1 and 3 on `[0, 1]`.
fn weighted(o: f64) -> Curve {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![[o, o, o], [o + 4.0, o, o]];
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(k, pts, Some(vec![1.0, 3.0])).unwrap(),
    ))
}

fn ext(lo: f64, hi: f64) -> Extent1d {
    Extent1d::new(lo, hi).unwrap()
}

/// The foot by [`Curve::invert`], checked equal to [`Curve::invert_within`]'s, which takes
/// no budget.
fn invert(c: &Curve, p: [f64; 3], domain: Option<&Extent1d>) -> Inversion {
    let q = Point3::new(p[0], p[1], p[2]);
    let got = c.invert(q, domain).unwrap();
    let mut budget = Budget::new(10);
    let within = c
        .invert_within(q, domain, &mut budget, &Stop::new())
        .unwrap();
    assert_eq!(got, within, "{p:?}");
    assert_eq!(budget.used(), 0, "{p:?}");
    got
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn a_polyline_foot_is_the_nearest_legs_projection() {
    let c = ell();
    // Below the first leg: 1 from it, 1.5 from the second.
    let f = invert(&c, [0.5, 1.0, 0.0], None);
    assert!(f.is_inside());
    assert!(close(f.foot().at, 0.5, 1e-15) && close(f.foot().distance, 1.0, 1e-15));
    // Beside the second leg, 1 up it: at 2 + 1.
    let f = invert(&c, [3.0, 1.0, 0.0], None);
    assert!(close(f.foot().at, 3.0, 1e-15) && close(f.foot().distance, 1.0, 1e-15));
    // Past the end: the end, 2 away.
    let f = invert(&c, [2.0, 5.0, 0.0], None);
    assert!(f.is_inside());
    assert_eq!(f.foot().at, 5.0);
    assert!(close(f.foot().distance, 2.0, 1e-15));
    // Off the plane, over the corner: the corner, at hypot(1, 1).
    let f = invert(&c, [2.0, 0.0, 1.0], None);
    assert_eq!(f.foot().at, 2.0);
    assert!(close(f.foot().distance, 1.0, 1e-15));
    // Every foot lies on the curve.
    for p in [[0.5, 1.0, 0.0], [3.0, 1.0, 0.0], [-1.0, -1.0, 2.0]] {
        let f = invert(&c, p, None).into_foot();
        let on = c.point(f.at);
        assert!((on - f.point).length() <= 1e-15, "{p:?}");
    }
}

#[test]
fn an_interval_clips_the_polyline_and_one_past_its_domain_is_outside() {
    let c = ell();
    // Beside the second leg, but only [0, 1.5] of the first leg is asked about: its end.
    let f = invert(&c, [3.0, 1.0, 0.0], Some(&ext(0.0, 1.5)));
    assert!(f.is_inside());
    assert_eq!(f.foot().at, 1.5);
    assert!(close(f.foot().distance, 1.5_f64.hypot(1.0), 1e-15));
    // An interval across the corner: the projection on the second leg is inside it.
    let f = invert(&c, [3.0, 1.0, 0.0], Some(&ext(1.0, 4.0)));
    assert!(f.is_inside() && close(f.foot().at, 3.0, 1e-15));
    // An interval past the domain: the whole curve's foot, outside.
    let f = invert(&c, [3.0, 1.0, 0.0], Some(&ext(6.0, 7.0)));
    assert!(!f.is_inside() && close(f.foot().at, 3.0, 1e-15));
    // An interval of one value: the point there.
    let f = invert(&c, [3.0, 1.0, 0.0], Some(&ext(1.0, 1.0)));
    assert!(f.is_inside());
    assert_eq!(f.foot().at, 1.0);
    assert!(close(f.foot().distance, 2.0_f64.hypot(1.0), 1e-15));
}

#[test]
fn a_rational_segments_foot_inverts_its_weighted_parameter() {
    for o in [0.0, 12_000.0] {
        let c = weighted(o);
        let tol = 1e-15 + 8.0 * f64::EPSILON * o;
        for x in [0.5, 2.0, 3.5] {
            let f = invert(&c, [o + x, o + 1.0, o], None);
            let s = x / (12.0 - 2.0 * x);
            assert!(f.is_inside());
            assert!(close(f.foot().at, s, 4.0 * tol), "{o} {x}: {}", f.foot().at);
            assert!(close(f.foot().distance, 1.0, tol), "{o} {x}");
        }
        // Clipped to [0, 0.2]: the end, x = 2.4 / 1.4 = 12 / 7.
        let f = invert(&c, [o + 2.0, o + 1.0, o], Some(&ext(0.0, 0.2)));
        assert_eq!(f.foot().at, 0.2);
        assert!(close(
            f.foot().distance,
            (2.0 - 12.0 / 7.0_f64).hypot(1.0),
            tol
        ));
    }
}

#[test]
fn a_point_on_a_nurbs_line_is_its_own_foot() {
    // A seam edge as a degree-1 NURBS line, queried at 0.964 of its length.
    let k = KnotVector::new(1, vec![0.0, 0.0, 12.0, 12.0]).unwrap();
    let (a, b) = ([28.875, -3.25, 0.0], [0.0, -3.25, 12.0]);
    let n = NurbsCurve::new(k, vec![a, b], None).unwrap();
    let c = Curve::Nurbs(Arc::new(n));
    let at = 0.964 * 12.0;
    let q = c.point(at);
    let f = invert(&c, [q.x, q.y, q.z], Some(&ext(0.0, 12.0)));
    assert!(f.is_inside());
    assert!(f.foot().distance <= 1e-13, "{}", f.foot().distance);
    assert!(close(f.foot().at, at, 1e-12));
}

#[test]
fn a_repeated_control_point_is_a_span_of_one_point() {
    // (0,0,0) (1,0,0) (1,0,0) (1,2,0): the middle span is the point (1, 0, 0).
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 4.0, 4.0]).unwrap();
    let pts = vec![[0.0; 3], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 2.0, 0.0]];
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
    // Nearest is the corner point: its first parameter, 1.
    let f = invert(&c, [2.0, -1.0, 0.0], None);
    assert_eq!(f.foot().at, 1.0);
    assert!(close(f.foot().distance, 2.0_f64.sqrt(), 1e-15));
    // Only the point span asked about: its start.
    let f = invert(&c, [5.0, 5.0, 0.0], Some(&ext(1.25, 1.75)));
    assert_eq!(f.foot().at, 1.25);
    assert!(close(f.foot().distance, 4.0_f64.hypot(5.0), 1e-15));
}
