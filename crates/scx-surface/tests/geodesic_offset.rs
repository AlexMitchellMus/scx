// Written for solidcorex. Apache-2.0.
//! Truth tests for [`geodesic_offset`] (research 86 IN3; the pin's `curve::geodesic_offset`
//! tests, against closed forms): a line on a plane offsets to the parallel lines either side,
//! a circle round a cylinder to the circles above and below, the equator of a sphere to the
//! latitudes `d / r` from it (its geodesics are meridians); an offset leaving the surface and
//! bad inputs are refused; every result is Sampled, owing `GeodesicOffset`.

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

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Cylinder, GeodesicOffset, GeodesicOffsetError, Plane, Side, Sphere, Surface, geodesic_offset,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn at_height(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn offset(
    s: &Surface,
    dom: &Extent2d,
    c: &Curve,
    over: Extent1d,
    d: f64,
    side: Side,
    tol: f64,
) -> Result<GeodesicOffset, GeodesicOffsetError> {
    geodesic_offset(
        s,
        dom,
        c,
        over,
        mm(d),
        side,
        mm(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// 201 points of the offset over `over`.
fn along(o: &GeodesicOffset, over: Extent1d) -> Vec<Point3> {
    (0..=200)
        .map(|i| o.curve.point(over.evaluate(f64::from(i) / 200.0)))
        .collect()
}

fn sampled(o: &GeodesicOffset) {
    assert_eq!(
        o.basis,
        Basis::Sampled {
            owed: Owed::GeodesicOffset
        }
    );
}

fn sheet() -> (Surface, Extent2d) {
    (
        Surface::Plane(Plane::new(world())),
        Extent2d::from_bounds(0.0, 0.0, 20.0, 10.0).unwrap(),
    )
}

#[test]
fn a_line_on_a_plane_offsets_to_the_parallel_line() {
    let (s, dom) = sheet();
    let line =
        Curve::Line(Line::new(Point3::new(2.0, 5.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let mut ys = Vec::new();
    for side in [Side::Left, Side::Right] {
        let o = offset(&s, &dom, &line, over, 3.0, side, 1e-6).unwrap();
        sampled(&o);
        assert!(o.worst.mm() <= 1e-6, "{o:?}");
        let pts = along(&o, over);
        for p in &pts {
            assert!(
                ((p.y - 5.0).abs() - 3.0).abs() <= 1e-6 && p.z.abs() <= 1e-9,
                "{p:?}"
            );
        }
        assert!((pts[0].x - 2.0).abs() <= 1e-6 && (pts[200].x - 18.0).abs() <= 1e-6);
        ys.push(pts[100].y);
    }
    // The two sides lie either side of the line, and Left is n x t: +y for +x on the xy plane.
    assert!(
        (ys[0] - 8.0).abs() <= 1e-6 && (ys[1] - 2.0).abs() <= 1e-6,
        "{ys:?}"
    );
}

#[test]
fn a_circle_round_a_cylinder_offsets_to_the_circles_above_and_below() {
    let cyl = Cylinder::new(world(), mm(5.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap();
    let round = Curve::Circle(Circle::new(at_height(5.0), mm(5.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
    let mut zs = Vec::new();
    for side in [Side::Left, Side::Right] {
        let o = offset(&s, &dom, &round, over, 2.0, side, 1e-5).unwrap();
        sampled(&o);
        for p in along(&o, over) {
            assert!((p.x.hypot(p.y) - 5.0).abs() <= 1e-5, "{p:?}");
            assert!(((p.z - 5.0).abs() - 2.0).abs() <= 1e-5, "{p:?}");
        }
        zs.push(o.curve.point(1.0).z);
    }
    zs.sort_by(f64::total_cmp);
    assert!(
        (zs[0] - 3.0).abs() <= 1e-5 && (zs[1] - 7.0).abs() <= 1e-5,
        "{zs:?}"
    );
}

/// On a sphere of radius 10 the equator offset 3 along the surface is the latitude 0.3 rad
/// north or south: the geodesics are meridians, so the offset bends with the sphere.
#[test]
fn the_equator_of_a_sphere_offsets_to_the_latitudes_d_over_r_from_it() {
    let s = Surface::Sphere(Sphere::new(world(), mm(10.0), Sense::Forward).unwrap());
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let equator = Curve::Circle(Circle::new(world(), mm(10.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
    let (z, r) = (10.0 * 0.3_f64.sin(), 10.0 * 0.3_f64.cos());
    for side in [Side::Left, Side::Right] {
        let o = offset(&s, &dom, &equator, over, 3.0, side, 1e-5).unwrap();
        sampled(&o);
        for p in along(&o, over) {
            assert!((p.z.abs() - z).abs() <= 1e-5, "{p:?}: z {z}");
            assert!((p.x.hypot(p.y) - r).abs() <= 1e-5, "{p:?}: r {r}");
        }
    }
}

#[test]
fn an_offset_off_the_surface_and_bad_inputs_are_refused() {
    let (s, dom) = sheet();
    // 1 from the sheet's edge at y = 10: the left side leaves it at 3.
    let near_edge =
        Curve::Line(Line::new(Point3::new(2.0, 9.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    assert_eq!(
        offset(&s, &dom, &near_edge, over, 3.0, Side::Left, 1e-6).unwrap_err(),
        GeodesicOffsetError::LeavesSurface
    );
    assert!(offset(&s, &dom, &near_edge, over, 3.0, Side::Right, 1e-6).is_ok());
    let line =
        Curve::Line(Line::new(Point3::new(2.0, 5.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    for (d, tol, want) in [
        (0.0, 1e-6, GeodesicOffsetError::Distance),
        (-1.0, 1e-6, GeodesicOffsetError::Distance),
        (f64::NAN, 1e-6, GeodesicOffsetError::Distance),
        (1.0, 0.0, GeodesicOffsetError::Tolerance),
        (1.0, f64::INFINITY, GeodesicOffsetError::Tolerance),
    ] {
        assert_eq!(
            offset(&s, &dom, &line, over, d, Side::Left, tol).unwrap_err(),
            want
        );
    }
    let point = Extent1d::new(0.5, 0.5).unwrap();
    assert_eq!(
        offset(&s, &dom, &line, point, 1.0, Side::Left, 1e-6).unwrap_err(),
        GeodesicOffsetError::Interval
    );
    // A curve off the sheet has no foot inside it.
    let off =
        Curve::Line(Line::new(Point3::new(30.0, 5.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    assert_eq!(
        offset(&s, &dom, &off, over, 1.0, Side::Left, 1e-6).unwrap_err(),
        GeodesicOffsetError::NoFoot
    );
}
