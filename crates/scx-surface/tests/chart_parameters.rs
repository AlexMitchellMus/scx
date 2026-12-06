// Written for solidcorex. Apache-2.0.
//! [`Surface::chart_parameters`]: the parameters of a point on a bare surface, turned by whole
//! periods toward a hint (the pin's `eval::plan::uv::qualified_parameters`, which SolidCraft
//! reads through solidcore-ops `face_surface::chart_parameters` on a face's evaluator). The pin
//! has no tests of it; these are new, against closed forms.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::{Cylinder, Plane, Surface};

fn cylinder() -> Surface {
    Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward)
        .unwrap()
        .into()
}

fn at(s: &Surface, p: Point3, near: Option<Point2>, tol: f64) -> Option<Point2> {
    s.chart_parameters(p, near, tol, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// A point of a cylinder has its parameters on the turn nearest the hint, and its own turn
/// with none.
#[test]
fn a_cylinder_point_has_its_parameters_on_the_turn_nearest_the_hint() {
    let s = cylinder();
    let uv = Point2::new(0.3, 5.0);
    let p = s.point(uv);
    let got = at(&s, p, None, 1e-9).unwrap();
    assert!(s.point(got).distance(p) < 1e-9, "{got:?}");
    // the turn is the rim's length: u is arc length on the radius
    let turn = s.domain().u.period().unwrap();
    assert!((turn - TAU * 5.0).abs() < 1e-12);
    for k in [-1.0, 1.0, 2.0] {
        let near = Point2::new(uv.x + k * turn + 0.1, uv.y);
        let got = at(&s, p, Some(near), 1e-9).unwrap();
        assert!((got.x - (uv.x + k * turn)).abs() < 1e-9, "{got:?}");
        assert!((got.y - uv.y).abs() < 1e-9, "{got:?}");
    }
}

/// A point a millimetre off the cylinder has no parameters within a micrometre, nor does a
/// point not finite.
#[test]
fn a_point_off_the_surface_or_not_finite_has_none() {
    let s = cylinder();
    let off = Point3::new(6.0 * fmath::cos(0.3), 6.0 * fmath::sin(0.3), 5.0);
    assert_eq!(at(&s, off, None, 1e-6), None);
    assert!(at(&s, off, None, 1.0 + 1e-9).is_some());
    assert_eq!(at(&s, Point3::new(f64::NAN, 0.0, 0.0), None, 1.0), None);
}

/// A plane has no period: a hint a long way off leaves the foot where it is.
#[test]
fn a_hint_does_not_move_a_parameter_with_no_period() {
    let s: Surface = Plane::new(Frame::WORLD).into();
    let p = Point3::new(3.0, -2.0, 0.0);
    let near = Point2::new(3.0 + 10.0 * TAU, -2.0 - 10.0 * TAU);
    let got = at(&s, p, Some(near), 1e-9).unwrap();
    assert!(got.distance(Point2::new(3.0, -2.0)) < 1e-12, "{got:?}");
}
