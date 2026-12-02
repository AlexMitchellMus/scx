// Written for solidcorex. Apache-2.0.
//! Truth tests for [`TangentField`] (research 86 IN3; the pin's `curve::tangent_field`
//! tests): on a plane the field is the cosine blend of its end vectors with the normal part
//! removed; round a cylinder each value is tangent (perpendicular to the radius) and is the
//! blend less its radial part; the derivative matches a central difference of the value;
//! the stored ends are returned unprojected (as the pin's); mismatched ends and bad
//! intervals are refused.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::assign_op_pattern
)]

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{CurveEnd, Cylinder, Plane, Surface, TangentField, TangentFieldError};

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn close(a: Vec3, b: Vec3, tol: f64) -> bool {
    (a - b).length() <= tol
}

fn blend(s: f64, a: Vec3, b: Vec3) -> Vec3 {
    let t = 0.5 * (s * std::f64::consts::PI).cos() + 0.5;
    a * t + b * (1.0 - t)
}

#[test]
fn plane_blends_and_drops_the_normal() {
    let uv = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let (a, b) = (Vec3::new(1.0, 0.0, 1.0), Vec3::new(0.0, 1.0, -3.0));
    let f = TangentField::new(
        uv,
        ext(0.0, 10.0),
        Surface::Plane(Plane::new(world())),
        a,
        b,
    )
    .unwrap();
    // The stored ends, unprojected, with no slope.
    assert_eq!(f.jet(0.0).unwrap(), (a, Vec3::ZERO));
    assert_eq!(f.jet(10.0).unwrap(), (b, Vec3::ZERO));
    for k in 1..20 {
        let t = 0.5 * k as f64;
        let mut want = blend(t / 10.0, a, b);
        want.z = 0.0;
        assert!(close(f.value(t).unwrap(), want, 1e-14), "t {t}");
    }
    assert!(close(
        f.value(5.0).unwrap(),
        Vec3::new(0.5, 0.5, 0.0),
        1e-15
    ));
}

#[test]
fn cylinder_values_are_tangent_and_derivative_matches() {
    let cyl = Cylinder::new(world(), Length::from_mm(5.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    // Round the cylinder at height 2, the whole way.
    let uv = Curve2::Line(Line2::new(Point2::new(0.0, 2.0), Vec2::new(period, 0.0)).unwrap());
    let (a, b) = (Vec3::new(0.3, 1.0, 0.7), Vec3::new(-1.0, 0.2, 0.4));
    let f = TangentField::new(uv.clone(), ext(0.0, 1.0), s.clone(), a, b).unwrap();
    for k in 1..40 {
        let t = k as f64 / 40.0;
        let p = s.point(uv.point(t));
        let r = Vec3::new(p.x, p.y, 0.0) * (1.0 / 5.0);
        let v = blend(t, a, b);
        let want = v - r * r.dot(v);
        let (got, d) = f.jet(t).unwrap();
        assert!(close(got, want, 1e-13), "t {t}: {got:?} {want:?}");
        assert!(got.dot(r).abs() <= 1e-13);
        // The pin's quarter-arc uv has second-derivative breaks at the quarters.
        if k % 10 != 0 {
            let h = 1e-6;
            let fd = (f.value(t + h).unwrap() - f.value(t - h).unwrap()) * (0.5 / h);
            assert!(close(d, fd, 1e-6), "t {t}: {d:?} {fd:?}");
        }
    }
}

#[test]
fn create_takes_end_tangents_and_checks_the_ends() {
    let plane = Surface::Plane(Plane::new(world()));
    let boundary =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let over = ext(0.0, 4.0);
    let uv = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let up = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 2.0, 0.0)).unwrap());
    let down =
        Curve::Line(Line::new(Point3::new(4.0, -3.0, 0.0), Vec3::new(0.0, 3.0, 0.0)).unwrap());
    let start = CurveEnd {
        curve: &up,
        param: 0.0,
        opposite: false,
    };
    let end = CurveEnd {
        curve: &down,
        param: 1.0,
        opposite: true,
    };
    let tol = Length::from_mm(1e-6);
    let f =
        TangentField::create(tol, &boundary, over, uv.clone(), plane.clone(), start, end).unwrap();
    assert_eq!(f.start(), Vec3::new(0.0, 2.0, 0.0));
    assert_eq!(f.end(), Vec3::new(0.0, -3.0, 0.0));
    assert_eq!(f.over(), over);

    let off = CurveEnd {
        curve: &up,
        param: 0.5,
        opposite: false,
    };
    assert_eq!(
        TangentField::create(tol, &boundary, over, uv.clone(), plane.clone(), off, end)
            .unwrap_err(),
        TangentFieldError::StartsApart { gap: 1.0 }
    );
    let off = CurveEnd {
        curve: &down,
        param: 0.0,
        opposite: true,
    };
    assert!(matches!(
        TangentField::create(tol, &boundary, over, uv.clone(), plane.clone(), start, off),
        Err(TangentFieldError::EndsApart { .. })
    ));
    let nan = Length::from_mm(f64::NAN);
    assert!(
        TangentField::create(nan, &boundary, over, uv.clone(), plane.clone(), start, end).is_err()
    );
    assert_eq!(
        TangentField::new(uv, ext(1.0, 1.0), plane, Vec3::ZERO, Vec3::ZERO).unwrap_err(),
        TangentFieldError::Interval
    );
}
