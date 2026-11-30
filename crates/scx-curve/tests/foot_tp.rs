// Written for solidcorex. Apache-2.0.
//! The nearest point of a NURBS curve (research 81, TP-nurbs-a; 02 §8.5), against closed forms:
//! the foot of an outside point on a rational quarter circle is the radial projection, at the
//! parameter its symmetry fixes, at distance `|p| - 1`; the foot on a cubic that runs away from
//! the point is the curve's start, at the distance to it; a search with no budget ends with its
//! error and no foot.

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

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

fn quarter() -> Curve {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let c = NurbsCurve::<3>::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    Curve::Nurbs(Arc::new(c))
}

#[test]
fn the_foot_on_a_quarter_circle_is_the_radial_projection() {
    let c = quarter();
    let h = core::f64::consts::FRAC_1_SQRT_2;
    // on the diagonal: the middle of the arc, by symmetry the middle of the parameter
    let p = Point3::new(2.0, 2.0, 0.0);
    let f = c
        .invert_within(p, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .into_foot();
    assert!((f.at - 0.5).abs() < 1e-9, "{}", f.at);
    assert!(
        (f.distance - (2.0 * 2.0_f64.sqrt() - 1.0)).abs() < 1e-9,
        "{}",
        f.distance
    );
    let q = c.point(f.at);
    assert!((q.x - h).abs() < 1e-9 && (q.y - h).abs() < 1e-9, "{q:?}");
    // off the diagonal, inside the quadrant: the foot is the point of the circle at the angle
    // of the query, at distance |p| - 1, and above the plane the distance is the hypotenuse
    for (x, y, z) in [
        (3.0, 1.0, 0.0),
        (0.5, 4.0, 0.0),
        (0.3, 0.2, 0.0),
        (2.0, 1.5, 0.75),
    ] {
        let p = Point3::new(x, y, z);
        let f = c
            .invert_within(p, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .into_foot();
        let rho = x.hypot(y);
        let want = (rho - 1.0).hypot(z);
        assert!(
            (f.distance - want).abs() < 1e-9,
            "{x} {y} {z}: {} against {want}",
            f.distance
        );
        let q = c.point(f.at);
        assert!(
            (q.x - x / rho).abs() < 1e-8 && (q.y - y / rho).abs() < 1e-8,
            "{q:?}"
        );
    }
}

#[test]
fn a_foot_beyond_an_end_is_the_end_and_a_search_with_no_budget_fails() {
    let c = NurbsCurve::<3>::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 2.0, 0.0],
            [3.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let c = Curve::Nurbs(Arc::new(c));
    // every point of the curve has x >= 0 and only the start has x = 0: from (-5, 0, 0) the start
    // is the nearest, at distance 5
    let f = c
        .invert_within(
            Point3::new(-5.0, 0.0, 0.0),
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .into_foot();
    assert!(f.at.abs() < 1e-12, "{}", f.at);
    assert!((f.distance - 5.0).abs() < 1e-12, "{}", f.distance);
    // and from (8, 0, 0) the end, at distance 5
    let f = c
        .invert_within(
            Point3::new(8.0, 0.0, 0.0),
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .into_foot();
    assert!((f.at - 1.0).abs() < 1e-12, "{}", f.at);
    assert!((f.distance - 5.0).abs() < 1e-12, "{}", f.distance);
    // no budget: an error, no foot
    let r = c.invert_within(
        Point3::new(2.0, 5.0, 0.0),
        None,
        &mut Budget::new(0),
        &Stop::new(),
    );
    assert!(r.is_err(), "{r:?}");
}
