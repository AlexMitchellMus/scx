// Written for solidcorex. Apache-2.0.
//! [`Curve::nearest_to_ray`]: the point of a free curve nearest a ray (the pin's
//! `query::curve::closest_point_to_ray`, which SolidCraft's welds call as solidcore-ops
//! `curve::closest_to_ray`), against closed forms.

#![allow(clippy::unwrap_used, clippy::float_cmp)]

use scx_curve::{Circle, Curve, Line, RayNearest};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

const TOL: f64 = 1e-9;

fn circle(r: f64) -> Curve {
    let xy = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    Curve::Circle(Circle::new(xy, Length::from_mm(r), Sense::Forward).unwrap())
}

fn nearest(c: &Curve, over: (f64, f64), origin: Point3, direction: Vec3) -> RayNearest {
    c.nearest_to_ray(
        Extent1d::new(over.0, over.1).unwrap(),
        &Line::new(origin, direction).unwrap(),
        TOL,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    )
    .unwrap()
}

/// A ray above the circle's plane along x: the distance squared is
/// `(t - 2 cos a)^2 + 4 sin^2 a + 25`, least at `a = 0`, `t = 2`, where it is 5.
#[test]
fn a_ray_above_a_circle_is_nearest_over_its_rim() {
    let got = nearest(
        &circle(2.0),
        (0.0, 2.0 * core::f64::consts::PI),
        Point3::new(0.0, 0.0, 5.0),
        Vec3::new(3.0, 0.0, 0.0),
    );
    assert!((got.distance - 5.0).abs() <= TOL, "{got:?}");
    assert!((got.depth - 2.0).abs() <= 1e-4, "{got:?}");
    assert!(
        got.point.distance(Point3::new(2.0, 0.0, 0.0)) <= 1e-4,
        "{got:?}"
    );
    assert!(
        got.on_ray.distance(Point3::new(got.depth, 0.0, 5.0)) <= 1e-12,
        "{got:?}"
    );
}

/// A ray pointing away from the curve is nearest it at its origin.
#[test]
fn a_ray_pointing_away_is_nearest_at_its_origin() {
    let got = nearest(
        &circle(2.0),
        (0.0, 2.0 * core::f64::consts::PI),
        Point3::new(5.0, 0.0, 0.0),
        Vec3::X,
    );
    assert!((got.distance - 3.0).abs() <= TOL, "{got:?}");
    assert_eq!(got.depth, 0.0);
    assert_eq!(got.on_ray, Point3::new(5.0, 0.0, 0.0));
    assert!(got.at.abs() <= 1e-4, "{got:?}");
}

/// Only the range asked is searched: over a quarter arc behind the ray's origin every point
/// is `sqrt(29)` from it, nearest at the origin.
#[test]
fn only_the_range_asked_is_searched() {
    let half_pi = core::f64::consts::FRAC_PI_2;
    let got = nearest(
        &circle(2.0),
        (half_pi, 2.0 * half_pi),
        Point3::new(0.0, 0.0, 5.0),
        Vec3::X,
    );
    assert!((got.distance - 29.0_f64.sqrt()).abs() <= TOL, "{got:?}");
    assert_eq!(got.depth, 0.0);
    assert!(got.at >= half_pi && got.at <= 2.0 * half_pi, "{got:?}");
}
