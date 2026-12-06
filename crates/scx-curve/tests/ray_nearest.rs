// Written for solidcorex. Apache-2.0.
//! [`Curve::nearest_to_ray`]: the point of a free curve nearest a ray (the pin's
//! `query::curve::closest_point_to_ray`, which SolidCraft's welds call as solidcore-ops
//! `curve::closest_to_ray`), against closed forms, with the pin's own tests
//! (solidcore-ops `tests/curve_closest_to_ray.rs`) carried over.

#![allow(clippy::unwrap_used, clippy::float_cmp)]

use std::sync::Arc;

use scx_curve::{Circle, Curve, CurveError, Degenerate, Line, Part, PropertyError, RayNearest};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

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

/// The pin's twisted cubic `(10 t, 10 t^2, 10 t^3)`, `t` from -1 to 1, as its exact Bezier
/// over `u = (t + 1) / 2` (control points from the polynomial's blossom). The pin fits it
/// through 17 points (`ep_curve`); the exact form gives a closed-form answer.
fn twisted() -> Curve {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let third = 10.0 / 3.0;
    let pts = vec![
        [-10.0, 10.0, -10.0],
        [-third, -third, 10.0],
        [third, -third, -10.0],
        [10.0, 10.0, 10.0],
    ];
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
}

/// Seen obliquely, the ray through a point of a space curve lands on that point at no
/// distance, with the curve's own parameter for it (the pin's
/// `a_ray_through_a_point_of_a_space_curve_lands_on_it`). The point is `t = 1/2`, `u = 3/4`.
#[test]
fn a_ray_through_a_point_of_a_space_curve_lands_on_it() {
    let on = Point3::new(5.0, 2.5, 1.25);
    let look = Vec3::new(0.3, -0.7, -0.5);
    let origin = on - look * 200.0;
    let got = nearest(&twisted(), (0.0, 1.0), origin, look);
    assert!(got.distance <= 1e-6, "{got:?}");
    assert!(got.point.distance(on) <= 1e-5, "{got:?}");
    assert!(got.on_ray.distance(on) <= 1e-5, "{got:?}");
    assert!((got.at - 0.75).abs() <= 1e-5, "{got:?}");
}

/// A circle seen obliquely: the ray through its point at 60 degrees lands there, the
/// parameter in radians (the pin's `a_ray_through_a_circle_lands_on_it_in_radians`).
#[test]
fn a_ray_through_a_circle_lands_on_it_in_radians() {
    let p = Point3::new(5.0, 8.660_254_037_844_386, 0.0);
    let look = Vec3::new(-0.2, 0.4, -1.0);
    let got = nearest(
        &circle(10.0),
        (0.0, 2.0 * core::f64::consts::PI),
        p - look * 50.0,
        look,
    );
    assert!(got.distance <= 1e-6, "{got:?}");
    assert!(got.point.distance(p) <= 1e-6, "{got:?}");
    assert!(
        (got.at - core::f64::consts::FRAC_PI_3).abs() <= 1e-7,
        "{got:?}"
    );
}

/// A ray pointing away from a line is nearest it at its origin (the pin's
/// `a_ray_pointing_away_is_nearest_at_its_origin`, on its line record).
///
/// The distance from `(x, 0, 0)` to the ray is `sqrt((x - 5)^2 + 9)`, about
/// `3 + (x - 5)^2 / 6` near its least: a distance proved within `TOL` places the point only
/// within `sqrt(6 TOL)` of `x = 5` (the pin asserts 1e-9 there, its solver's own landing).
#[test]
fn a_ray_pointing_away_from_a_line_is_nearest_at_its_origin() {
    let line = Curve::Line(Line::through(Point3::ORIGIN, Point3::new(10.0, 0.0, 0.0)).unwrap());
    let origin = Point3::new(5.0, 3.0, 0.0);
    let got = nearest(&line, (0.0, 1.0), origin, Vec3::Y);
    let placed = (6.0 * TOL).sqrt();
    assert!((got.distance - 3.0).abs() <= TOL, "{got:?}");
    assert!(got.on_ray.distance(origin) <= TOL, "{got:?}");
    assert!(
        got.point.distance(Point3::new(5.0, 0.0, 0.0)) <= placed,
        "{got:?}"
    );
    assert!((got.at - 0.5).abs() <= placed / 10.0, "{got:?}");
}

/// Malformed rays are refused (the pin's `malformed_rays_are_refused`, one
/// `Error::Argument` there): a direction of no length or not finite and an origin not
/// finite where the ray is made ([`Line::new`]), a tolerance not positive by the query.
#[test]
fn malformed_rays_are_refused() {
    let at = Point3::new(0.0, 1.0, 0.0);
    assert!(matches!(
        Line::new(at, Vec3::new(0.0, 0.0, 0.0)),
        Err(CurveError::Degenerate(Degenerate::Direction { .. }))
    ));
    assert_eq!(
        Line::new(at, Vec3::new(f64::NAN, 1.0, 0.0)).err(),
        Some(CurveError::NotFinite(Part::Direction))
    );
    assert_eq!(
        Line::new(Point3::new(f64::INFINITY, 1.0, 0.0), -Vec3::Y).err(),
        Some(CurveError::NotFinite(Part::Origin))
    );
    let line = Curve::Line(Line::through(Point3::ORIGIN, Point3::new(10.0, 0.0, 0.0)).unwrap());
    let got = line.nearest_to_ray(
        Extent1d::new(0.0, 1.0).unwrap(),
        &Line::new(at, -Vec3::Y).unwrap(),
        0.0,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    );
    assert!(
        matches!(got, Err(PropertyError::Tolerance { .. })),
        "{got:?}"
    );
}
