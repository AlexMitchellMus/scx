// Written for solidcorex. Apache-2.0.
//! The meridian reduction against closed forms: a ball in a paraboloid cup touching at its tip
//! (row PF1551, brep-bench BB3), a larger ball crossing it, a whole meridian circle and a
//! circle off the axis.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::domain::Clamp;
use scx_num::units::Length;
use scx_nurbs::{KnotVector, NurbsCurve};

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

/// The circle of radius `r` about `(0, 0, h)` in the plane `y = 0`, `t = 0` at `+x` and
/// `t = pi / 2` at the top.
fn meridian(h: f64, r: f64) -> Curve {
    let f = Frame::new(Point3::new(0.0, 0.0, h), -Vec3::Y, Vec3::X).unwrap();
    Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
}

fn hits(c: &Curve, ce: &Extent1d) -> Vec<CurveSurfaceHit> {
    let (s, se) = cup();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    super::super::intersect_curve(c, ce, &s, &se, res, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

fn seam() -> Extent1d {
    Extent1d::new(-FRAC_PI_2, FRAC_PI_2).unwrap()
}

#[test]
fn a_ball_s_seam_touches_a_cup_of_its_curvature_only_at_the_tip() {
    let c = meridian(5.0, 5.0);
    let found = hits(&c, &seam());
    assert_eq!(found.len(), 1, "{found:?}");
    let CurveSurfaceHit::Point {
        t, point, contact, ..
    } = found[0]
    else {
        panic!("{found:?}")
    };
    assert_eq!(t, -FRAC_PI_2);
    assert!((point - Point3::ORIGIN).length() <= 1e-12, "{point:?}");
    assert_eq!(contact, Contact::Tangent);
}

#[test]
fn a_larger_ball_s_seam_crosses_the_cup_at_the_closed_form_height() {
    // r^2 + (z - 5)^2 = 36 on r^2 = 10 z: z^2 = 11.
    let c = meridian(5.0, 6.0);
    let found = hits(&c, &seam());
    assert_eq!(found.len(), 1, "{found:?}");
    let CurveSurfaceHit::Point { point, contact, .. } = found[0] else {
        panic!("{found:?}")
    };
    let z = f64::sqrt(11.0);
    assert!((point.z - z).abs() <= 1e-9, "{point:?}");
    assert!((point.x - f64::sqrt(10.0 * z)).abs() <= 1e-9, "{point:?}");
    assert_eq!(contact, Contact::Crossing);
}

#[test]
fn a_whole_meridian_circle_crosses_on_both_sides_of_the_axis() {
    let c = meridian(5.0, 6.0);
    let found = hits(&c, &Extent1d::new(-PI, PI).unwrap());
    assert_eq!(found.len(), 2, "{found:?}");
    let z = f64::sqrt(11.0);
    let x = f64::sqrt(10.0 * z);
    let mut xs: Vec<f64> = found
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Point { point, contact, .. } => {
                assert!((point.z - z).abs() <= 1e-9, "{point:?}");
                assert_eq!(*contact, Contact::Crossing);
                point.x
            }
            CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
        })
        .collect();
    xs.sort_by(f64::total_cmp);
    assert!(
        (xs[0] + x).abs() <= 1e-9 && (xs[1] - x).abs() <= 1e-9,
        "{xs:?}"
    );
}

#[test]
fn a_whole_meridian_circle_through_the_tip_touches_there() {
    let c = meridian(5.0, 5.0);
    let found = hits(&c, &Extent1d::new(-PI, PI).unwrap());
    assert_eq!(found.len(), 1, "{found:?}");
    let CurveSurfaceHit::Point { t, contact, .. } = found[0] else {
        panic!("{found:?}")
    };
    assert_eq!(t, -FRAC_PI_2);
    assert_eq!(contact, Contact::Tangent);
}

#[test]
fn only_a_circle_on_the_axis_in_a_plane_through_it_takes_the_route() {
    let (s, _) = cup();
    let Surface::Procedural(q) = &s else { panic!() };
    assert!(Meridian::of(&meridian(5.0, 5.0), &seam(), q).is_some());
    // Off the axis.
    let f = Frame::new(Point3::new(0.5, 0.0, 5.0), -Vec3::Y, Vec3::X).unwrap();
    let off = Curve::Circle(Circle::new(f, Length::from_mm(5.0), Sense::Forward).unwrap());
    assert!(Meridian::of(&off, &seam(), q).is_none());
    // An arc whose ends are off the axis.
    let part = Extent1d::new(-FRAC_PI_2, 0.0).unwrap();
    assert!(Meridian::of(&meridian(5.0, 5.0), &part, q).is_none());
    // A plane across the axis.
    let f = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let across = Curve::Circle(Circle::new(f, Length::from_mm(5.0), Sense::Forward).unwrap());
    assert!(Meridian::of(&across, &Extent1d::new(-PI, PI).unwrap(), q).is_none());
}
