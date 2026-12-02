// Written for solidcorex. Apache-2.0.
//! Truth tests for [`plane_of`] (research 86 IN3; the pin's `curve::plane_of` tests, and
//! the application's `curve_plane` ones): pieces in one plane give it with a deviation
//! within the tolerance, a twisted or collinear set gives none, a circle lies in its frame's
//! plane, and sizes past the bound are refused.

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

use scx_curve::{Circle, Curve, Line, Parabola, PlaneOfError, plane_of};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// A clamped cubic through its control points `points`, over `[0, 1]`.
fn spline(points: &[[f64; 3]], weights: Option<Vec<f64>>) -> Curve {
    let n = points.len();
    let mut knots = vec![0.0; 4];
    knots.extend((1..n - 3).map(|i| i as f64 / (n - 3) as f64));
    knots.extend([1.0; 4]);
    let k = KnotVector::new(3, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(k, points.to_vec(), weights).unwrap(),
    ))
}

/// The segment from `a` to `b`, as a line over `[0, 1]`.
fn segment(a: [f64; 3], b: [f64; 3]) -> Curve {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    Curve::Line(Line::new(a, b - a).unwrap())
}

#[test]
fn a_spline_and_a_line_in_one_plane_give_it() {
    let wave = spline(
        &[
            [0.0, 0.0, 5.0],
            [10.0, 4.0, 5.0],
            [20.0, -3.0, 5.0],
            [30.0, 2.0, 5.0],
        ],
        None,
    );
    let line = segment([30.0, 2.0, 5.0], [0.0, 0.0, 5.0]);
    let plane = plane_of(&[(&wave, ext(0.0, 1.0)), (&line, ext(0.0, 1.0))], mm(1e-6))
        .unwrap()
        .unwrap();
    assert_eq!(plane.origin, Point3::new(0.0, 0.0, 5.0));
    assert!(plane.normal.z.abs() > 1.0 - 1e-15, "{:?}", plane.normal);
    assert!(plane.deviation.mm() < 1e-12, "{:?}", plane.deviation);
    // Every point of both pieces is within the deviation of the plane: z = 5.
    for c in [&wave, &line] {
        for k in 0..=64 {
            let p = c.point(f64::from(k) / 64.0);
            assert!((p.z - 5.0).abs() <= plane.deviation.mm() + 1e-15, "{p:?}");
        }
    }
}

#[test]
fn a_twisted_spline_is_no_plane_unless_the_tolerance_takes_it() {
    let pts = |z: f64| {
        [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, z],
        ]
    };
    let twisted = spline(&pts(1.0), None);
    let whole = ext(0.0, 1.0);
    assert_eq!(plane_of(&[(&twisted, whole)], mm(1e-6)), Ok(None));
    let slightly = spline(&pts(1e-8), None);
    let plane = plane_of(&[(&slightly, whole)], mm(1e-6)).unwrap().unwrap();
    assert!(plane.deviation.mm() <= 1e-6 && plane.deviation.mm() >= 0.0);
    // The deviation holds the true distance of the far control point from the plane.
    let far = Point3::new(0.0, 10.0, 1e-8) - plane.origin;
    assert!(far.dot(plane.normal).abs() <= plane.deviation.mm());
    assert!(plane_of(&[(&twisted, whole)], mm(2.0)).unwrap().is_some());
}

#[test]
fn collinear_pieces_or_one_point_span_no_plane() {
    let a = segment([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = segment([2.0, 2.0, 2.0], [5.0, 5.0, 5.0]);
    let whole = ext(0.0, 1.0);
    assert_eq!(plane_of(&[(&a, whole), (&b, whole)], mm(1e-6)), Ok(None));
    assert_eq!(plane_of(&[(&a, ext(0.5, 0.5))], mm(1e-6)), Ok(None));
}

#[test]
fn a_circle_lies_in_its_frames_plane() {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let x = Vec3::new(s, s, 0.0);
    let y = Vec3::new(-0.5, 0.5, s);
    let z = x.cross(y);
    let frame = Frame::new(Point3::new(1.0, 2.0, 3.0), z, x).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(4.0), Sense::Forward).unwrap());
    let plane = plane_of(&[(&circle, ext(0.0, 1.0))], mm(1e-9))
        .unwrap()
        .unwrap();
    let along = plane.normal.dot(z).abs() / z.length();
    assert!((along - 1.0).abs() < 1e-12, "{:?}", plane.normal);
    for k in 0..64 {
        let p = circle.point(f64::from(k) * 0.1);
        assert!((p - plane.origin).dot(plane.normal).abs() <= plane.deviation.mm());
    }
}

#[test]
fn pieces_too_large_for_the_bound_are_refused_not_read_as_a_plane() {
    let a = segment([0.0; 3], [1e200, 0.0, 0.0]);
    let b = segment([0.0; 3], [0.0, 1e200, 0.0]);
    let whole = ext(0.0, 1.0);
    assert_eq!(
        plane_of(&[(&a, whole), (&b, whole)], mm(1e-6)),
        Err(PlaneOfError::BoundOverflows)
    );
}

#[test]
fn bad_input_is_refused() {
    let line = segment([0.0; 3], [1.0, 0.0, 0.0]);
    let whole = ext(0.0, 1.0);
    assert_eq!(plane_of(&[], mm(1e-6)), Err(PlaneOfError::NoPieces));
    assert_eq!(
        plane_of(&[(&line, whole)], mm(0.0)),
        Err(PlaneOfError::Tolerance)
    );
    assert_eq!(
        plane_of(&[(&line, whole)], mm(f64::NAN)),
        Err(PlaneOfError::Tolerance)
    );
    let wave = spline(
        &[[0.0; 3], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0], [3.0, 1.0, 0.0]],
        None,
    );
    assert_eq!(
        plane_of(&[(&wave, ext(0.0, 2.0))], mm(1e-6)),
        Err(PlaneOfError::OutsideDomain)
    );
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let para = Curve::Parabola(Parabola::new(f, mm(1.0), Sense::Forward).unwrap());
    assert_eq!(
        plane_of(&[(&para, whole)], mm(1e-6)),
        Err(PlaneOfError::Unsupported)
    );
}
