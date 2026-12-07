// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use crate::{Cone, Cylinder, Plane, Sphere, Torus};
use core::f64::consts::TAU;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use std::sync::Arc;

fn frame() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.3, -0.2, 1.0),
        Vec3::new(1.0, 0.4, 0.0),
    )
    .unwrap()
}

/// The least distance from `p` to the points `at(theta, h)` of a cone's nappe over a fine
/// grid: at least the surface's distance, so no floor may pass it.
fn sampled(p: Point3, at: impl Fn(f64, f64) -> Point3, hs: (f64, f64)) -> f64 {
    let n = 800;
    let mut best = f64::INFINITY;
    for i in 0..=n {
        for j in 0..=n {
            let t = TAU * f64::from(i) / f64::from(n);
            let h = hs.0 + (hs.1 - hs.0) * f64::from(j) / f64::from(n);
            best = best.min(at(t, h).distance(p));
        }
    }
    best
}

/// A surface, its exact distance (or a sampled one), and how far below it the floor may be.
type Kind = (Surface, Box<dyn Fn(Point3) -> f64>, f64);

fn points() -> Vec<Point3> {
    vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(7.0, 3.0, -2.0),
        Point3::new(-4.0, 9.0, 6.5),
        Point3::new(2.5, -1.0, 12.0),
        Point3::new(1.2, -2.1, 0.7),
    ]
}

/// Each analytic kind: the floor never passes the surface's distance (closed form, or a
/// cone's nappe sampled), and comes within rounding of it (the sampling's error for the cone).
#[test]
fn an_analytic_surfaces_floor_is_its_distance_and_never_more() {
    let f = frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let (x, y) = (f.x().as_vec(), f.y().as_vec());
    let mm = Length::from_mm;
    let about = move |p: Point3| {
        let v = p - o;
        let h = v.dot(z);
        ((v - z * h).length(), h)
    };
    let kinds: Vec<Kind> = vec![
        (
            Surface::Plane(Plane::new(f)),
            Box::new(move |p: Point3| (p - o).dot(z).abs()),
            1e-12,
        ),
        (
            Surface::Sphere(Sphere::new(f, mm(3.5), Sense::Forward).unwrap()),
            Box::new(move |p: Point3| ((p - o).length() - 3.5).abs()),
            1e-12,
        ),
        (
            Surface::Cylinder(Cylinder::new(f, mm(2.0), Sense::Forward).unwrap()),
            Box::new(move |p: Point3| (about(p).0 - 2.0).abs()),
            1e-12,
        ),
        (
            Surface::Torus(Torus::new(f, mm(5.0), mm(1.5), Sense::Forward).unwrap()),
            Box::new(move |p: Point3| {
                let (rho, h) = about(p);
                (scx_num::fmath::hypot(rho - 5.0, h) - 1.5).abs()
            }),
            1e-12,
        ),
        (
            Surface::Cone(Cone::new(f, mm(2.0), 0.4, Sense::Forward).unwrap()),
            Box::new(move |p: Point3| {
                let k = scx_num::fmath::tan(0.4);
                let at = |t: f64, h: f64| {
                    let r = 2.0 + h * k;
                    o + z * h + (x * cos(t) + y * sin(t)) * r
                };
                sampled(p, at, (-2.0 / k, 30.0))
            }),
            0.08,
        ),
    ];
    for (i, (s, exact, slack)) in kinds.iter().enumerate() {
        for p in points() {
            let got = s.distance_floor(p, None, 0.0).unwrap();
            let want = exact(p);
            assert!(got <= want, "kind {i} at {p:?}: {got} past {want}");
            assert!(
                got >= want - slack,
                "kind {i} at {p:?}: {got} far below {want}"
            );
        }
    }
}

/// A NURBS piece of a sphere: its floor never passes the distance of any of its points, and
/// the splitting reaches a distance asked below its own.
#[test]
fn a_nurbs_surfaces_floor_is_certified_and_reaches_what_is_asked() {
    let f = frame();
    let sphere = Sphere::new(f, Length::from_mm(3.5), Sense::Forward).unwrap();
    let over = Extent2d::from_bounds(0.1, 0.2, 0.6, 0.8).unwrap();
    let n = Surface::Nurbs(Arc::new(sphere.to_nurbs(&over).unwrap()));
    for p in points() {
        // the piece's points sampled over its own box
        let mut seen = f64::INFINITY;
        for i in 0..=200 {
            for j in 0..=200 {
                let u = 0.1 + 0.5 * f64::from(i) / 200.0;
                let v = 0.2 + 0.6 * f64::from(j) / 200.0;
                seen = seen.min(n.point(Point2::new(u, v)).distance(p));
            }
        }
        let whole = n.distance_floor(p, None, f64::INFINITY).unwrap();
        assert!(whole <= seen, "{p:?}: {whole} past {seen}");
        let asked = 0.9 * seen;
        let got = n.distance_floor(p, None, asked).unwrap();
        assert!(
            got <= seen && got >= asked,
            "{p:?}: {got} for {asked} of {seen}"
        );
        // over a box inside: never below the whole surface's floor reached the same way
        let inner = Extent2d::from_bounds(0.2, 0.3, 0.5, 0.7).unwrap();
        let part = n.distance_floor(p, Some(&inner), asked).unwrap();
        assert!(part >= asked, "{p:?}: {part} for {asked}");
    }
}

/// A point not finite proves nothing.
#[test]
fn a_point_not_finite_has_no_floor() {
    let s = Surface::Plane(Plane::new(frame()));
    assert!(
        s.distance_floor(Point3::new(f64::NAN, 0.0, 0.0), None, 1.0)
            .is_none()
    );
}
