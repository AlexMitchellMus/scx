// Written for solidcorex. Apache-2.0.
//! Truth tests for [`ProjectedCurve`] (research 86 IN3; the pin's `curve::projected_curve`
//! tests): a tilted circle projected parallel onto a plane is the ellipse of the cosine;
//! a perspective image is where the eye's ray meets the plane, and its derivatives (exact
//! here, the pin's are not) match differences of its points; the "rotation" is the pin's
//! formula; degenerate vectors are refused and a point in the eye's plane has no image.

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

use scx_curve::{Circle, Curve, Line, ProjectedCurve, Projection, ProjectionError};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

fn close(a: Vec3, b: Vec3, tol: f64) -> bool {
    (a - b).length() <= tol
}

/// A circle of radius 2 about the origin in the plane tilted 60 degrees about x.
fn tilted() -> Curve {
    let a = 60f64.to_radians();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -a.sin(), a.cos()),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap())
}

/// Central differences of `f` at `t`: first and second.
fn diffs(f: impl Fn(f64) -> Point3, t: f64, h: f64) -> (Vec3, Vec3) {
    let (a, b, c) = (f(t - h), f(t), f(t + h));
    ((c - a) * (0.5 / h), (c - b + (a - b)) * (1.0 / (h * h)))
}

#[test]
fn a_tilted_circle_projects_to_its_ellipse() {
    let pr = Projection::parallel(Point3::new(0.0, 0.0, -3.0), Vec3::new(0.0, 0.0, 7.0)).unwrap();
    let c = ProjectedCurve::new(tilted(), pr);
    for k in 0..64 {
        let t = k as f64 * 0.37;
        let p = c.point(t).unwrap();
        assert!((p.z + 3.0).abs() <= 1e-14, "on the plane");
        let e = (p.x / 2.0).powi(2) + (p.y / 1.0).powi(2);
        assert!((e - 1.0).abs() <= 1e-13, "t {t}: {e}");
        let j = c.jet::<2>(t, Approach::Above).unwrap();
        assert_eq!(j.point, p);
        // Linear map: the base derivatives with their z dropped.
        let b = tilted().jet::<2>(t, Approach::Above);
        for i in 0..2 {
            assert!(close(j.d[i], Vec3::new(b.d[i].x, b.d[i].y, 0.0), 1e-14));
        }
    }
}

#[test]
fn a_perspective_image_is_on_the_eye_ray_with_exact_derivatives() {
    let eye = Point3::new(1.0, -2.0, 10.0);
    let pr = Projection::perspective(Point3::ORIGIN, Vec3::new(0.0, 0.0, 2.0), eye).unwrap();
    let base = tilted();
    let c = ProjectedCurve::new(base.clone(), pr);
    for k in 1..40 {
        let t = k as f64 * 0.151;
        let p = base.point(t);
        let q = c.point(t).unwrap();
        // On the plane and on the ray from the eye through p.
        assert!(q.z.abs() <= 1e-14);
        assert!((q - eye).cross(p - eye).length() <= 1e-12 * (p - eye).length_squared());
        let j = c.jet::<2>(t, Approach::Above).unwrap();
        let (d1, d2) = diffs(|t| c.point(t).unwrap(), t, 1e-4);
        assert!(close(j.d[0], d1, 1e-7), "t {t}: {:?} {d1:?}", j.d[0]);
        assert!(close(j.d[1], d2, 1e-5), "t {t}: {:?} {d2:?}", j.d[1]);
    }
    // A point in the eye's plane (z = 10) has no image.
    let flat =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 10.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let c = ProjectedCurve::new(flat, pr);
    assert_eq!(c.point(0.5), None);
    assert!(c.jet::<1>(0.5, Approach::Above).is_none());
}

#[test]
fn the_rotation_is_the_pins_plane_projection() {
    // Axis z through (1, 1, 0); x hint not normal to it is made so.
    let pr = Projection::rotation(
        Point3::new(1.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 3.0),
        Vec3::new(2.0, 0.0, 5.0),
    )
    .unwrap();
    assert_eq!(
        pr,
        Projection::Rotation {
            origin: Point3::new(1.0, 1.0, 0.0),
            axis: Vec3::new(0.0, 0.0, 1.0),
            x: Vec3::new(1.0, 0.0, 0.0)
        }
    );
    let line =
        Curve::Line(Line::new(Point3::new(4.0, 5.0, 2.0), Vec3::new(1.0, 1.0, 1.0)).unwrap());
    let c = ProjectedCurve::new(line, pr);
    // o + z ((p - o) . z) + x ((p - o) . x): y is dropped to the axis's.
    assert_eq!(c.point(1.0).unwrap(), Point3::new(5.0, 1.0, 3.0));
    assert_eq!(
        c.jet::<1>(1.0, Approach::Above).unwrap().d[0],
        Vec3::new(1.0, 0.0, 1.0)
    );
}

#[test]
fn degenerate_projections_are_refused() {
    let o = Point3::ORIGIN;
    let z = Vec3::new(0.0, 0.0, 1.0);
    assert_eq!(
        Projection::parallel(o, Vec3::ZERO),
        Err(ProjectionError::NormalZero)
    );
    assert_eq!(
        Projection::parallel(o, Vec3::new(f64::NAN, 0.0, 1.0)),
        Err(ProjectionError::NormalZero)
    );
    assert_eq!(
        Projection::parallel(Point3::new(f64::INFINITY, 0.0, 0.0), z),
        Err(ProjectionError::NotFinite)
    );
    assert_eq!(
        Projection::perspective(o, z, Point3::new(0.0, f64::NAN, 1.0)),
        Err(ProjectionError::NotFinite)
    );
    assert_eq!(
        Projection::rotation(o, z, Vec3::ZERO),
        Err(ProjectionError::AuxiliaryZero)
    );
    assert_eq!(
        Projection::rotation(o, z, z * 4.0),
        Err(ProjectionError::AuxiliaryAlongAxis)
    );
    assert_eq!(
        Projection::rotation(o, Vec3::ZERO, z),
        Err(ProjectionError::NormalZero)
    );
}
