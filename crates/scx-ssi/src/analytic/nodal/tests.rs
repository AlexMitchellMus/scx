// Written for solidcorex. Apache-2.0.
//! The nodal closed form against the research-73 truths: Viviani's curve at two scales and
//! the tangent tee (square cylinders), the class's exact tests, clipping and direction.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Sphere, Surface};
use scx_testkit::ssi_truth::{Truth, cylinders_perpendicular, viviani};

use crate::analytic::{Intersection, IntersectionCurve, intersect};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [ox, oy, oz] = o;
    let [zx, zy, zz] = z;
    let [xx, xy, xz] = x;
    Frame::new(
        Point3::new(ox, oy, oz),
        Vec3::new(zx, zy, zz),
        Vec3::new(xx, xy, xz),
    )
    .unwrap()
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-6)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn sphere(c: [f64; 3], r: f64) -> (Surface, Extent2d) {
    let s = Sphere::new(
        frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let h = core::f64::consts::FRAC_PI_2;
    let (lo, hi) = (
        s.from_step(Point2::new(0.0, -h)),
        s.from_step(Point2::new(TAU, h)),
    );
    (
        Surface::Sphere(s),
        Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
    )
}

fn cylinder(o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: [f64; 2]) -> (Surface, Extent2d) {
    let c = Cylinder::new(frame(o, z, x), Length::from_mm(r), Sense::Forward).unwrap();
    let (lo, hi) = (
        c.from_step(Point2::new(0.0, h[0])),
        c.from_step(Point2::new(TAU, h[1])),
    );
    (
        Surface::Cylinder(c),
        Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
    )
}

fn solve(a: &(Surface, Extent2d), b: &(Surface, Extent2d)) -> Closed<Intersection> {
    intersect(&a.0, &a.1, &b.0, &b.1, acc(), res())
}

fn pieces(r: &Closed<Intersection>) -> (&[IntersectionCurve], Vec<Point3>) {
    match r.as_solved() {
        Some(Intersection::Pieces { curves, points }) => {
            (curves, points.iter().map(|p| p.point).collect())
        }
        other => panic!("{other:?}"),
    }
}

fn p3(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// Each curve is a NURBS on both surfaces (by the truth's exact distances), every sample
/// lies on the truth's curve, the truth's curve is covered, each curve runs along
/// `n_a x n_b` and the node is the one answer point.
fn check(r: &Closed<Intersection>, t: &Truth, scale: f64, lobes: usize) {
    let (curves, points) = pieces(r);
    assert_eq!(curves.len(), lobes, "{}", t.name);
    let mut polylines = Vec::new();
    for c in curves {
        assert!(matches!(c.curve, Curve::Nurbs(_)), "{:?}", c.curve);
        let (t0, t1) = (c.span.min(), c.span.max());
        let n = 4000;
        let mut line = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let s = t0 + (t1 - t0) * i as f64 / n as f64;
            let p = c.curve.point(s);
            assert!(
                t.residual(p3(p)) <= 1e-12 * scale,
                "{}: off the surfaces by {}",
                t.name,
                t.residual(p3(p))
            );
            line.push(p3(p));
            if i % 50 == 25 {
                let h = 1e-6 * (t1 - t0);
                let d = c.curve.point(s + h) - c.curve.point(s - h);
                let (na, nb) = (t.a.normal(p3(p)).unwrap(), t.b.normal(p3(p)).unwrap());
                let n = Vec3::new(na[0], na[1], na[2]).cross(Vec3::new(nb[0], nb[1], nb[2]));
                assert!(d.dot(n) > 0.0, "{}: against n_a x n_b at {s}", t.name);
            }
        }
        polylines.push(line);
    }
    let to = t.to_truth(&polylines);
    assert!(to <= 1e-9 * scale, "{}: {to} from the truth", t.name);
    let from = t.from_truth(&polylines, 400);
    assert!(
        from <= 1e-5 * scale,
        "{}: the truth {from} from the curves",
        t.name
    );
    let node = t.nodes[0].point;
    assert_eq!(points.len(), 1, "{}: {points:?}", t.name);
    let d = Point3::new(node[0], node[1], node[2]).distance(points[0]);
    assert!(d <= 1e-12 * scale, "{}: node off by {d}", t.name);
    // Both lobes start and end at the node.
    for c in curves {
        for s in [c.span.min(), c.span.max()] {
            assert!(c.curve.point(s).distance(points[0]) <= 1e-12 * scale);
        }
        // A whole lobe is closed to the bit (the Boolean reads it as a loop).
        let [lo, hi] = [c.span.min(), c.span.max()].map(|s| c.curve.point(s));
        assert_eq!(lo, hi, "{}: a lobe's ends", t.name);
    }
}

/// Viviani's curve of `a`: the sphere of `2a` and the cylinder of `a` through its centre.
fn viviani_pair(a: f64, h: f64) -> [(Surface, Extent2d); 2] {
    [
        sphere([0.0; 3], 2.0 * a),
        cylinder([a, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], a, [-h, h]),
    ]
}

#[test]
fn viviani_at_two_scales_both_orders() {
    for a in [5.0, 5000.0] {
        let t = viviani(a).unwrap();
        let [s, c] = viviani_pair(a, 3.0 * a);
        check(&solve(&s, &c), &t, a, 2);
        let mut swapped = t.clone();
        core::mem::swap(&mut swapped.a, &mut swapped.b);
        check(&solve(&c, &s), &swapped, a, 2);
    }
}

/// The tangent tee: radii 3 (axis z) and 5 (axis x, 2 off in y), as the truth places them.
#[test]
fn square_cylinders_internally_tangent() {
    for k in [1.0, 1000.0] {
        let t = cylinders_perpendicular(3.0 * k, 5.0 * k, 2.0 * k).unwrap();
        let small = cylinder(
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            3.0 * k,
            [-10.0 * k, 10.0 * k],
        );
        let big = cylinder(
            [-10.0 * k, 2.0 * k, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            5.0 * k,
            [0.0, 20.0 * k],
        );
        check(&solve(&small, &big), &t, k, 2);
        let mut swapped = t.clone();
        core::mem::swap(&mut swapped.a, &mut swapped.b);
        check(&solve(&big, &small), &swapped, k, 2);
    }
}

/// Off the class by one rounding step: not this closed form (the general path traces it).
#[test]
fn off_by_a_rounding_is_not_the_class() {
    let a = 5.0;
    let s = sphere([0.0; 3], 2.0 * a);
    let c = cylinder(
        [a + 1e-15 * a, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        a,
        [-3.0 * a, 3.0 * a],
    );
    assert!(matches!(solve(&s, &c), Closed::General));
    let small = cylinder([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 3.0, [-9.0, 9.0]);
    let tilted = cylinder(
        [-10.0, 2.0, 0.0],
        [1.0, 0.0, 1e-12],
        [0.0, 1.0, 0.0],
        5.0,
        [0.0, 20.0],
    );
    assert!(matches!(solve(&small, &tilted), Closed::General));
}

/// A cylinder shorter than the curve's height: each lobe is cut at the cylinder's ends, the
/// pieces inside its extent only; the node stays.
#[test]
fn clipped_to_the_extents() {
    let a = 5.0;
    let t = viviani(a).unwrap();
    let [s, c] = viviani_pair(a, a);
    let r = solve(&s, &c);
    let (curves, points) = pieces(&r);
    assert_eq!(points.len(), 1);
    // Each lobe's middle (z = -+2a) is cut away: two pieces per lobe, from the node to
    // the height `+-a`.
    assert_eq!(curves.len(), 4);
    for c in curves {
        let (t0, t1) = (c.span.min(), c.span.max());
        for i in 0..=100 {
            let p = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 100.0);
            assert!(p.z.abs() <= a + 1e-9, "{p:?}");
            assert!(t.residual(p3(p)) <= 1e-12 * a);
        }
        let ends = [c.curve.point(t0), c.curve.point(t1)];
        let at_node = ends
            .iter()
            .filter(|e| e.distance(points[0]) <= 1e-9)
            .count();
        let at_rim = ends
            .iter()
            .filter(|e| (e.z.abs() - a).abs() <= 1e-9)
            .count();
        assert_eq!((at_node, at_rim), (1, 1), "{ends:?}");
    }
}
