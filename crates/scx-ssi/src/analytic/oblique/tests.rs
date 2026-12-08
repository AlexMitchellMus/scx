// Written for solidcorex. Apache-2.0.
//! Truth for a cylinder against the extrusion of its own circle: every point of each curve
//! is on both surfaces in closed form (its distance from the axis, and its foot on the
//! circle's plane along the direction), the ellipse's ends are where the closed form puts
//! them, and the curves cross at the silhouette.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Closed, Cone, Cylinder, Extrusion, Procedural, Sphere, Surface};

use super::super::{Contact, Intersection, IntersectionCurve, intersect};
use super::Oblique;

const R: f64 = 2.0;

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-7)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn z_frame(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The cylinder of radius 2 about `z` over heights `[0, 4]`.
fn cylinder() -> (Surface, Extent2d) {
    cylinder_at(Point3::new(0.0, 0.0, 0.0))
}

/// The cylinder of radius 2 along `z` from `o` over heights `[0, 4]`.
fn cylinder_at(o: Point3) -> (Surface, Extent2d) {
    let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(frame, Length::from_mm(R), Sense::Forward).unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, TAU * R, 4.0).unwrap();
    (Surface::Cylinder(c), e)
}

/// The cylinder's circle at height `h` (radius `r`) over the angles `[a, b]`, slid by
/// `along` over `[0, 1]`.
fn slid(h: f64, r: f64, [a, b]: [f64; 2], along: Vec3) -> (Surface, Extent2d, Oblique) {
    let circle = Circle::new(z_frame(h), Length::from_mm(r), Sense::Forward).unwrap();
    let e = Extrusion::new(
        &Curve::Circle(circle),
        Extent1d::new(a, b).unwrap(),
        along,
        Extent1d::new(0.0, 1.0).unwrap(),
    )
    .unwrap();
    let u = e.range();
    let x = Extent2d::from_bounds(u.min(), 0.0, u.max(), 1.0).unwrap();
    let k = Oblique::of(&e, &x).unwrap();
    (
        Surface::Procedural(Arc::new(Procedural::new(e).unwrap())),
        x,
        k,
    )
}

fn pieces(x: Closed<Intersection>) -> (Vec<IntersectionCurve>, Vec<Point3>) {
    match x {
        Closed::Solved(Intersection::Pieces { curves, points }) => {
            (curves, points.into_iter().map(|p| p.point).collect())
        }
        other => panic!("not pieces: {other:?}"),
    }
}

/// Every curve's points are on the cylinder and on the extrusion within its extent.
fn on_both(curves: &[IntersectionCurve], k: &Oblique) {
    on_both_at(curves, k, Vec3::new(0.0, 0.0, 0.0));
}

/// [`on_both`] for the cylinder along `z` from `shift`.
fn on_both_at(curves: &[IntersectionCurve], k: &Oblique, shift: Vec3) {
    for c in curves {
        assert_eq!(c.contact, Contact::Transversal);
        for i in 0..=16 {
            let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 16.0;
            let p = c.curve.point(t);
            let (x, y) = (p.x - shift.x, p.y - shift.y);
            let rho = (x * x + y * y).sqrt();
            assert!((rho - R).abs() < 1e-9, "{p:?} off the cylinder");
            let z = p.z - shift.z;
            assert!(z > -1e-9 && z < 4.0 + 1e-9, "{p:?} past the cylinder");
            assert!(k.contains(p, 1e-9), "{p:?} off the extrusion");
        }
    }
}

/// A whole rim circle slid by `(3, 1, 2)`: the circle, cut at the two silhouette points
/// `+-R (z x w^)`, and the ellipse's two arcs from them up to the extrusion's top, where
/// `t = -2 R (c . w^) / |w| = 1`, at height 2.
#[test]
fn a_rim_slid_aslant_meets_its_cylinder_in_two_conics() {
    let (c, ce) = cylinder();
    let along = Vec3::new(3.0, 1.0, 2.0);
    let (s, se, k) = slid(0.0, R, [0.0, TAU], along);
    for swap in [false, true] {
        let x = if swap {
            intersect(&c, &ce, &s, &se, acc(), res())
        } else {
            intersect(&s, &se, &c, &ce, acc(), res())
        };
        let (curves, points) = pieces(x);
        on_both(&curves, &k);
        let flat = |c: &IntersectionCurve| {
            (0..=4).all(|i| {
                c.curve
                    .point(c.span.min() + 0.25 * f64::from(i) * (c.span.max() - c.span.min()))
                    .z
                    .abs()
                    < 1e-9
            })
        };
        assert_eq!(curves.iter().filter(|c| flat(c)).count(), 2, "{curves:?}");
        assert_eq!(curves.len(), 4, "{curves:?}");
        // The silhouette, where `E` lies in the cylinder's tangent plane: `3 x + y = 0`.
        let side = Vec3::new(-1.0, 3.0, 0.0) * (R / 10.0_f64.sqrt());
        assert_eq!(points.len(), 2, "{points:?}");
        for p in &points {
            let d = (*p - Point3::ORIGIN - side)
                .length()
                .min((*p - Point3::ORIGIN + side).length());
            assert!(d < 1e-9, "{p:?}");
        }
        // The ellipse's far ends at the extrusion's top: height 2.
        let tops = curves
            .iter()
            .filter(|c| !flat(c))
            .flat_map(|c| [c.curve.point(c.span.min()), c.curve.point(c.span.max())])
            .filter(|p| p.z > 1.0)
            .count();
        assert_eq!(tops, 2, "{curves:?}");
        for c in curves.iter().filter(|c| !flat(c)) {
            for p in [c.curve.point(c.span.min()), c.curve.point(c.span.max())] {
                assert!(p.z.abs() < 1e-9 || (p.z - 2.0).abs() < 1e-9, "{p:?}");
            }
        }
    }
}

/// The short arc of PF2021 (the seam to past the silhouette, 1.25 rad): the circle's arc and
/// one ellipse arc, from the silhouette point inside the arc.
#[test]
fn a_short_rim_arc_slid_aslant_meets_its_cylinder_on_both_conics() {
    let (c, ce) = cylinder();
    let along = Vec3::new(3.0, 1.0, 2.0);
    // The silhouette `(-1, 3)` lies at angle `pi - atan 3`; the arc runs past it.
    let mid = PI - scx_num::fmath::atan(3.0);
    let (s, se, k) = slid(0.0, R, [mid - 0.6, mid + 0.65], along);
    let (curves, points) = pieces(intersect(&c, &ce, &s, &se, acc(), res()));
    on_both(&curves, &k);
    assert_eq!(curves.len(), 3, "{curves:?}");
    assert_eq!(points.len(), 1, "{points:?}");
}

/// The procedural's normal is the region's, same way round.
#[test]
fn the_region_normal_is_the_surfaces() {
    let (s, se, k) = slid(1.0, R, [0.3, 4.0], Vec3::new(-1.0, 2.0, 0.5));
    for (u, v) in [(0.2, 0.1), (0.5, 0.7), (0.9, 0.4)] {
        let uv = Point2::new(
            se.x_min() + u * (se.x_max() - se.x_min()),
            se.y_min() + v * (se.y_max() - se.y_min()),
        );
        let p = s.point(uv);
        let n = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
        let m = k.normal(p);
        assert!(n.cross(m).length() < 1e-9 * m.length() && n.dot(m) > 0.0);
        assert!(k.contains(p, 1e-9));
        let step = k.step_of(p);
        assert!((step.y - uv.y).abs() < 1e-12);
    }
}

/// A circle off the cylinder (another radius) or one tilted off square to the axis is not
/// this pair.
#[test]
fn a_circle_off_the_cylinder_is_not_its_own() {
    let (c, ce) = cylinder();
    let (s, se, _) = slid(0.0, 2.5, [0.0, TAU], Vec3::new(3.0, 1.0, 2.0));
    assert!(super::own_circle(&c, &ce, &s, &se, 1e-6).is_none());
}

/// The rim slid onto a cylinder through its far circle (`v = 1`, the slid copy's rim, here
/// the top of a copy over heights `[-2, 2]`): the same two conics about that circle. The
/// ellipse lies below it at `v - 1 = -2 R (c . w^) / |w|`, in `[-1, 0]` for `c . w^` in
/// `[0, sqrt(10) / 4]`: two arcs from the silhouette points down to the extrusion's start at
/// height 0, as the first case mirrored.
#[test]
fn a_rim_slid_aslant_meets_a_cylinder_through_its_far_circle() {
    let along = Vec3::new(3.0, 1.0, 2.0);
    let shift = Vec3::new(3.0, 1.0, -2.0);
    let (c, ce) = cylinder_at(Point3::ORIGIN + shift);
    let (s, se, k) = slid(0.0, R, [0.0, TAU], along);
    let (curves, points) = pieces(intersect(&s, &se, &c, &ce, acc(), res()));
    on_both_at(&curves, &k, shift);
    assert_eq!(curves.len(), 4, "{curves:?}");
    assert_eq!(points.len(), 2, "{points:?}");
    let low = curves
        .iter()
        .flat_map(|c| [c.curve.point(c.span.min()), c.curve.point(c.span.max())])
        .filter(|p| p.z.abs() < 1e-9)
        .count();
    assert_eq!(low, 2, "{curves:?}");
}

/// Row PF2021, a cone: the frustum of radius 4 at `z = 0` narrowing to 2 at `z = 10` (slope
/// `-1/5`), its bottom rim slid by `(3, 1, 2)`. Every point of each curve is on the cone (its
/// distance from the axis is `4 - z / 5`) and on the extrusion; the curves cross at the
/// cone's silhouette along `E`, where `c . w = kappa e_z`: `cos phi = -2 / (5 sqrt 10)` from
/// `w^`, at the rim's height.
#[test]
fn a_cone_rim_slid_aslant_meets_its_cone_in_two_conics() {
    let slope: f64 = -0.2;
    let cone = Cone::new(
        z_frame(0.0),
        Length::from_mm(4.0),
        scx_num::fmath::atan(slope),
        Sense::Forward,
    )
    .unwrap();
    let ce = Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap();
    let c = Surface::Cone(cone);
    let along = Vec3::new(3.0, 1.0, 2.0);
    let (s, se, k) = slid(0.0, 4.0, [0.0, TAU], along);
    for swap in [false, true] {
        let x = if swap {
            intersect(&c, &ce, &s, &se, acc(), res())
        } else {
            intersect(&s, &se, &c, &ce, acc(), res())
        };
        let (curves, points) = pieces(x);
        assert_eq!(curves.len(), 4, "{curves:?}");
        for cv in &curves {
            assert_eq!(cv.contact, Contact::Transversal);
            for i in 0..=16 {
                let t = cv.span.min() + (cv.span.max() - cv.span.min()) * f64::from(i) / 16.0;
                let p = cv.curve.point(t);
                let rho = (p.x * p.x + p.y * p.y).sqrt();
                assert!(
                    (rho - (4.0 + slope * p.z)).abs() < 1e-9,
                    "{p:?} off the cone"
                );
                assert!(p.z > -1e-9 && p.z < 10.0 + 1e-9, "{p:?} past the cone");
                assert!(k.contains(p, 1e-9), "{p:?} off the extrusion");
            }
        }
        let w = 10.0_f64.sqrt();
        let lean = slope * 2.0 / w;
        let (wh, side) = (
            Vec3::new(3.0, 1.0, 0.0) * (1.0 / w),
            Vec3::new(-1.0, 3.0, 0.0) * (1.0 / w),
        );
        let across = (1.0 - lean * lean).sqrt();
        assert_eq!(points.len(), 2, "{points:?}");
        for p in &points {
            let q = *p - Point3::ORIGIN;
            let d = (q - (wh * lean + side * across) * 4.0)
                .length()
                .min((q - (wh * lean - side * across) * 4.0).length());
            assert!(d < 1e-9, "{p:?}");
        }
    }
}

/// A sphere: the ball of radius 2 about the origin, its circle at height 1 (radius
/// `sqrt 3`) slid by `(3, 1, 2)` over `[0, 1]`. A point `c + t E` of the extrusion is on the
/// sphere at `t = 0` or `t = -2 (c . E) / |E|^2`, which is `c` mirrored in the plane through
/// the centre square to `E`: every point of each curve is on the sphere, on the extrusion,
/// and on the circle or its mirror image; the two cross where `c . E = 0`, the silhouette.
#[test]
fn a_circle_of_a_sphere_slid_aslant_meets_it_in_the_circle_and_its_mirror_image() {
    let sphere = Sphere::new(z_frame(0.0), Length::from_mm(R), Sense::Forward).unwrap();
    let c = Surface::Sphere(sphere);
    let ce = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let along = Vec3::new(3.0, 1.0, 2.0);
    let rho = 3.0_f64.sqrt();
    let (s, se, k) = slid(1.0, rho, [0.0, TAU], along);
    let unit = along * (1.0 / along.length());
    let mirror = |p: Point3| {
        let q = p - Point3::ORIGIN;
        q - unit * (2.0 * q.dot(unit))
    };
    let on_circle =
        |q: Vec3| (q.z - 1.0).abs() < 1e-9 && ((q.x * q.x + q.y * q.y).sqrt() - rho).abs() < 1e-9;
    for swap in [false, true] {
        let x = if swap {
            intersect(&c, &ce, &s, &se, acc(), res())
        } else {
            intersect(&s, &se, &c, &ce, acc(), res())
        };
        let (curves, points) = pieces(x);
        let mut mirrored = 0;
        for cv in &curves {
            assert_eq!(cv.contact, Contact::Transversal);
            let mid = cv.curve.point(0.5 * (cv.span.min() + cv.span.max()));
            if !on_circle(mid - Point3::ORIGIN) {
                mirrored += 1;
            }
            for i in 0..=16 {
                let t = cv.span.min() + (cv.span.max() - cv.span.min()) * f64::from(i) / 16.0;
                let p = cv.curve.point(t);
                assert!(
                    ((p - Point3::ORIGIN).length() - R).abs() < 1e-9,
                    "{p:?} off the sphere"
                );
                assert!(k.contains(p, 1e-9), "{p:?} off the extrusion");
                assert!(
                    on_circle(p - Point3::ORIGIN) || on_circle(mirror(p)),
                    "{p:?} on neither"
                );
            }
        }
        assert!(mirrored > 0, "{curves:?}");
        assert_eq!(points.len(), 2, "{points:?}");
        for p in &points {
            assert!(
                (*p - Point3::ORIGIN).dot(along).abs() < 1e-9,
                "{p:?} off the silhouette"
            );
            assert!(on_circle(*p - Point3::ORIGIN), "{p:?}");
        }
    }
}

/// A circle off the sphere (another radius) is not its own.
#[test]
fn a_circle_off_the_sphere_is_not_its_own() {
    let sphere = Sphere::new(z_frame(0.0), Length::from_mm(R), Sense::Forward).unwrap();
    let c = Surface::Sphere(sphere);
    let ce = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let (s, se, _) = slid(1.0, 1.5, [0.0, TAU], Vec3::new(3.0, 1.0, 2.0));
    assert!(super::own_circle(&c, &ce, &s, &se, 1e-6).is_none());
}
