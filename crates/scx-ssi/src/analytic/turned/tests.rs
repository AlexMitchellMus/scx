// Written for solidcorex. Apache-2.0.
//! A ball against a paraboloid cup turned about its axis, against the closed forms (PF1551).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_num::domain::Clamp;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Revolution;

use super::*;

/// The paraboloid `z = r^2 / 10` up to `z = 5`, turned about z from its exact cubic section.
fn cup() -> (Surface, Extent2d) {
    let a = f64::sqrt(50.0);
    let section = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [a / 3.0, 0.0, 0.0],
            [2.0 * a / 3.0, 0.0, 5.0 / 3.0],
            [a, 0.0, 5.0],
        ],
        None,
    )
    .unwrap();
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(section)),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(
        Procedural::new(Definition::Revolution(r)).unwrap(),
    ));
    let se = s.domain().working(Clamp::Sample, Clamp::Sample);
    (s, se)
}

fn ball(c: Point3, r: f64) -> (Surface, Extent2d) {
    let f = Frame::new(c, Vec3::Z, Vec3::X).unwrap();
    let s = Surface::Sphere(Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap());
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (s, e)
}

fn tol() -> Length {
    Length::from_mm(1e-5)
}

#[test]
fn a_ball_of_the_cup_s_curvature_touches_it_only_at_the_tip() {
    let (s, se) = cup();
    let (b, be) = ball(Point3::new(0.0, 0.0, 5.0), 5.0);
    for (first, order) in [((&b, &be), (&s, &se)), ((&s, &se), (&b, &be))] {
        let Some(Closed::Solved(Intersection::Pieces { curves, points })) =
            sphere_revolution(first.0, first.1, order.0, order.1, tol())
        else {
            panic!("not solved")
        };
        assert!(curves.is_empty(), "{curves:?}");
        assert_eq!(points.len(), 1, "{points:?}");
        assert!((points[0].point - Point3::ORIGIN).length() <= 1e-12);
        assert_eq!(points[0].contact, Contact::Tangent);
    }
}

#[test]
fn a_larger_ball_crosses_the_cup_in_the_closed_form_parallel() {
    // r^2 + (z - 5)^2 = 36 on r^2 = 10 z: z^2 = 11.
    let (s, se) = cup();
    let (b, be) = ball(Point3::new(0.0, 0.0, 5.0), 6.0);
    let Some(Closed::Solved(Intersection::Pieces { curves, points })) =
        sphere_revolution(&b, &be, &s, &se, tol())
    else {
        panic!("not solved")
    };
    assert!(points.is_empty(), "{points:?}");
    assert_eq!(curves.len(), 1, "{curves:?}");
    let Curve::Circle(c) = &curves[0].curve else {
        panic!("{curves:?}")
    };
    let z = f64::sqrt(11.0);
    assert!((c.frame().origin() - Point3::new(0.0, 0.0, z)).length() <= 1e-9);
    assert!((c.radius().mm() - f64::sqrt(10.0 * z)).abs() <= 1e-9);
    assert_eq!(curves[0].contact, Contact::Transversal);
}

#[test]
fn a_ball_off_the_axis_or_a_part_turn_takes_no_closed_form_here() {
    let (s, se) = cup();
    let (b, be) = ball(Point3::new(0.5, 0.0, 5.0), 5.0);
    assert!(sphere_revolution(&b, &be, &s, &se, tol()).is_none());
    let (b, be) = ball(Point3::new(0.0, 0.0, 5.0), 5.0);
    let half =
        se.with_x_interval(Extent1d::new(se.x_min(), 0.5 * (se.x_min() + se.x_max())).unwrap());
    assert!(sphere_revolution(&b, &be, &s, &half, tol()).is_none());
}
