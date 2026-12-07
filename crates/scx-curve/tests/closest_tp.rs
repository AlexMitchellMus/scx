// Written for solidcorex. Apache-2.0.
//! Truth tests for the nearest point of a curve (TP-curve-b, research 81 §22; 83 §5): a query
//! a hair from a circle's centre, on the circle kind and on its rational NURBS form, has its
//! foot at the query's own angle; and the foot of a cubic is the point where the query's offset
//! is square to the tangent and no sample is nearer. No number is read from the pin or from an
//! earlier run of scx.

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

use std::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_curve::{Circle, Closest, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

const R: f64 = 5.0;

/// The query at distance `rho` from the centre, at 30 degrees.
fn near_centre(rho: f64) -> (Point3, [f64; 2]) {
    let a = 30f64.to_radians();
    (
        Point3::new(rho * a.cos(), rho * a.sin(), 0.0),
        [R * a.cos(), R * a.sin()],
    )
}

/// A query `rho` from the centre of a circle of radius 5 is nearest the circle at its own angle,
/// `5 - rho` away. The distance to the circle is flat there to first order in the angle, so the
/// angle is only as sure as the query's direction: its error is about `eps / rho`.
#[test]
fn a_circle_foot_from_near_its_centre_is_at_the_queries_angle() {
    let c = Circle::new(Frame::WORLD, Length::from_mm(R), Sense::Forward).unwrap();
    for rho in [1e-2, 1e-4, 1e-6] {
        let (q, want) = near_centre(rho);
        let Closest::One(f) = c.closest(q) else {
            panic!("rho {rho}: not one foot")
        };
        let angle = 30f64.to_radians();
        assert!(
            (f.at - angle).abs() <= 256.0 * f64::EPSILON / rho,
            "rho {rho}: foot at {} for angle {angle}",
            f.at
        );
        assert!(
            (f.distance - (R - rho)).abs() <= 64.0 * f64::EPSILON * R,
            "rho {rho}"
        );
        assert!((f.point.x - want[0]).abs() <= 1e-9 && (f.point.y - want[1]).abs() <= 1e-9);
    }
}

/// The same circle as a rational quadratic NURBS in four quarters (weights `1, 1/sqrt 2`): the
/// certified search finds the nearest point of a query near the centre. Its answer is certified
/// in distance (to a gap of about 1e-12 of the size), and the distance is flat there: it moves
/// by `R rho phi^2 / (2 (R - rho))` for an angle `phi` off the query's, so the foot's angle is
/// certain only to `sqrt(2 gap (R - rho) / (R rho))`.
#[test]
fn a_rational_circle_foot_from_near_its_centre_is_at_the_queries_angle() {
    let w = FRAC_1_SQRT_2;
    let quarters = [
        [R, 0.0],
        [R, R],
        [0.0, R],
        [-R, R],
        [-R, 0.0],
        [-R, -R],
        [0.0, -R],
        [R, -R],
        [R, 0.0],
    ];
    let pts: Vec<[f64; 3]> = quarters.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let weights: Vec<f64> = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { w }).collect();
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let c = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(KnotVector::new(2, knots).unwrap(), pts, Some(weights)).unwrap(),
    ));
    for rho in [1e-2, 1e-4, 1e-6] {
        let (q, want) = near_centre(rho);
        let r = c
            .invert_within(q, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        let f = r.into_foot();
        let gap = 2e-11;
        let phi = (2.0 * gap * (R - rho) / (R * rho)).sqrt();
        let off = ((f.point.x - want[0]).powi(2) + (f.point.y - want[1]).powi(2)).sqrt();
        assert!(
            off <= R * phi,
            "rho {rho}: foot at ({}, {}) for ({}, {})",
            f.point.x,
            f.point.y,
            want[0],
            want[1]
        );
        assert!(
            (f.distance - (R - rho)).abs() <= 1e-10,
            "rho {rho}: {}",
            f.distance
        );
    }
}

/// The cubic Hermite curve from (0,0,0) with tangent (1,1,0) to (2,0,0) with tangent (1,-1,0),
/// as the Bezier cubic of the control points `P0, P0 + T0/3, P1 - T1/3, P1`.
fn hermite() -> NurbsCurve<3> {
    NurbsCurve::<3>::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0 / 3.0, 1.0 / 3.0, 0.0],
            [5.0 / 3.0, 1.0 / 3.0, 0.0],
            [2.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap()
}

/// The foot of a query on the cubic is square to the tangent where it is inside the curve and
/// no sample of the curve is nearer, whether the query is above, below, beside or past the ends.
#[test]
fn a_cubic_foot_is_square_to_its_tangent_and_no_sample_is_nearer() {
    let c = Curve::Nurbs(Arc::new(hermite()));
    let raw = hermite();
    let point = |t: f64| {
        let x = raw.point(t, Approach::Above).unwrap();
        Point3::new(x[0], x[1], x[2])
    };
    // The curve is symmetric about x = 1 and its nearest point to (1, 2, 0) is on the axis.
    let on_axis = c
        .invert_within(
            Point3::new(1.0, 2.0, 0.0),
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .into_foot();
    assert!((on_axis.at - 0.5).abs() < 1e-8, "{}", on_axis.at);
    for q in [
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.3, 0.2, 0.0),
        Point3::new(1.5, -0.4, 0.0),
        Point3::new(1.0, 0.1, 2.0),
        Point3::new(-0.5, -0.5, 0.0),
        Point3::new(2.6, 0.0, 0.0),
    ] {
        let f = c
            .invert_within(q, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .into_foot();
        let mut best = f64::INFINITY;
        for i in 0..=20000 {
            best = best.min((point(f64::from(i) / 20000.0) - q).length());
        }
        assert!(
            f.distance <= best + 1e-12,
            "{q:?}: {} against sample {best}",
            f.distance
        );
        assert!(
            f.distance >= best - 1e-6,
            "{q:?}: {} against sample {best}",
            f.distance
        );
        if f.at > 1e-9 && f.at < 1.0 - 1e-9 {
            let h = 1e-6;
            let tangent = (point(f.at + h) - point(f.at - h)) / (2.0 * h);
            let offset = q - f.point;
            assert!(
                offset.dot(tangent).abs() <= 1e-6 * offset.length().max(1.0),
                "{q:?}: offset not square to the tangent at {}",
                f.at
            );
        }
    }
}

/// The pin's `an_edge_on_a_tightly_wound_spline_ends_on_its_vertexs_own_turn` (#22991, #23015):
/// a quadratic spline round a helix whose turns (0.5 apart) lie closer together than its
/// control points (100 degrees apart). The point the curve passes at 14.07 has its foot there,
/// on its own turn, not on the next one up or down: the inversion is global, so the pin's
/// local-minimum sweep over samples has no scx counterpart to port.
#[test]
fn a_point_on_a_tightly_wound_spline_has_its_foot_on_its_own_turn() {
    let pts: Vec<[f64; 3]> = (0..30)
        .map(|i| {
            let a = f64::from(i) * 100f64.to_radians();
            [
                10.0 * a.cos(),
                10.0 * a.sin(),
                0.5 * a / std::f64::consts::TAU,
            ]
        })
        .collect();
    let knots = [
        vec![0.0; 3],
        (1..28).map(f64::from).collect(),
        vec![28.0; 3],
    ]
    .concat();
    let c = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(KnotVector::new(2, knots).unwrap(), pts, None).unwrap(),
    ));
    let q = c.point(14.07);
    let f = c
        .invert_within(q, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .into_foot();
    assert!((f.at - 14.07).abs() < 1e-9, "foot at {}", f.at);
    assert!(f.distance < 1e-9, "{}", f.distance);
}
