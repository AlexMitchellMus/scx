// Written for solidcorex. Apache-2.0.
//! Truth for an extrusion lying in a plane: the regions' areas follow from the generator's
//! data in closed form (a parallelogram's base times its height), not from a run.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Closed, Extrusion, Plane, Procedural, Surface};

use super::super::{Intersection, Overlap, intersect};

fn acc(t: f64) -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(t)).unwrap();
    [a, a]
}

fn res(t: f64) -> Resolution {
    Resolution::new(Length::from_mm(t)).unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
    Extent2d::from_bounds(x0, y0, x1, y1).unwrap()
}

/// The plane `z = 0`, uv its `x` and `y`.
fn ground() -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
    ))
}

fn extrusion(c: &Curve, u: Extent1d, along: Vec3, v: Extent1d) -> (Surface, Extent2d) {
    let e = Extrusion::new(c, u, along, v).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(e).unwrap()));
    let x = rect(u.min(), v.min(), u.max(), v.max());
    (s, x)
}

/// The line `(-1, -1, z) + u x` over `[0, 2]` swept along `2 y` over `[0, 1]`: the square
/// `[-1, 1]^2` at height `z`.
fn square_at(z: f64) -> (Surface, Extent2d) {
    let line = Line::new(Point3::new(-1.0, -1.0, z), Vec3::X).unwrap();
    extrusion(
        &Curve::Line(line),
        ext(0.0, 2.0),
        Vec3::new(0.0, 2.0, 0.0),
        ext(0.0, 1.0),
    )
}

fn area(poly: &[Point2]) -> f64 {
    0.5 * poly
        .iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(p, q)| p.x * q.y - p.y * q.x)
        .sum::<f64>()
}

fn pieces(got: Closed<Intersection>) -> Vec<Overlap> {
    match got {
        Closed::Solved(Intersection::Coincident(o)) => o,
        other => panic!("not coincident: {other:?}"),
    }
}

#[test]
fn a_swept_line_in_the_plane_is_its_square() {
    let (s, se) = square_at(0.0);
    let pe = rect(-0.5, -0.5, 0.5, 0.5);
    let o = pieces(intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9)));
    // The plane's half-square is all of the overlap: area 1 in the plane's uv, and the
    // extrusion's `[0.5, 1.5] x [0.25, 0.75]` in its own.
    let on_b: f64 = o.iter().map(|p| area(&p.on_b).abs()).sum();
    let on_a: f64 = o.iter().map(|p| area(&p.on_a).abs()).sum();
    assert!((on_b - 1.0).abs() < 1e-12, "{on_b}");
    assert!((on_a - 0.5).abs() < 1e-12, "{on_a}");
    for p in &o {
        assert_eq!(p.on_a.len(), p.on_b.len());
        for (a, b) in p.on_a.iter().zip(&p.on_b) {
            let q = s.point(*a);
            assert!((q - Point3::new(b.x, b.y, 0.0)).length() < 1e-12);
        }
    }
}

#[test]
fn the_plane_first_swaps_the_pieces() {
    let (s, se) = square_at(0.0);
    let pe = rect(-0.5, -0.5, 0.5, 0.5);
    let ab = pieces(intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9)));
    let ba = pieces(intersect(&ground(), &pe, &s, &se, acc(1e-9), res(1e-9)));
    assert_eq!(ab.len(), ba.len());
    for (x, y) in ab.iter().zip(&ba) {
        // The plane's polygon is now first and the extrusion's second.
        assert_eq!(y.on_a.len(), x.on_b.len());
        assert!((area(&y.on_a).abs() - area(&x.on_b).abs()).abs() < 1e-12);
        assert!((area(&y.on_b).abs() - area(&x.on_a).abs()).abs() < 1e-12);
    }
}

#[test]
fn a_parabola_swept_in_its_plane_covers_its_base_times_its_height() {
    // `G(u)` from (0, 0) through (1, 0.2) to (2, 0) (one quadratic span), swept along `y`
    // over [0, 1]: each strip is a parallelogram of base `dx` and height 1, so the region
    // is 2 whatever the curve does in `y`.
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(
        k,
        vec![[0.0, 0.0, 0.0], [1.0, 0.2, 0.0], [2.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let (s, se) = extrusion(
        &Curve::Nurbs(Arc::new(c)),
        ext(0.0, 1.0),
        Vec3::Y,
        ext(0.0, 1.0),
    );
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    let o = pieces(intersect(&s, &se, &ground(), &pe, acc(1e-6), res(1e-6)));
    let on_b: f64 = o.iter().map(|p| area(&p.on_b).abs()).sum();
    let on_a: f64 = o.iter().map(|p| area(&p.on_a).abs()).sum();
    assert!((on_b - 2.0).abs() < 1e-9, "{on_b}");
    assert!((on_a - 1.0).abs() < 1e-9, "{on_a}");
    // Each vertex pair is one point within the tolerance.
    for p in &o {
        for (a, b) in p.on_a.iter().zip(&p.on_b) {
            assert!((s.point(*a) - Point3::new(b.x, b.y, 0.0)).length() <= 1e-6);
        }
    }
}

#[test]
fn a_rational_point_off_the_plane_is_not_in_it() {
    // The middle control point lifted 1 mm: the curve leaves the plane, no certificate.
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(
        k,
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 0.0, 0.0]],
        Some(vec![1.0, 0.5, 1.0]),
    )
    .unwrap();
    let (s, se) = extrusion(
        &Curve::Nurbs(Arc::new(c)),
        ext(0.0, 1.0),
        Vec3::Y,
        ext(0.0, 1.0),
    );
    let got = intersect(
        &s,
        &se,
        &ground(),
        &rect(-5.0, -5.0, 5.0, 5.0),
        acc(1e-6),
        res(1e-6),
    );
    assert!(!matches!(got, Closed::Solved(Intersection::Coincident(_))));
}

#[test]
fn lifted_or_tilted_is_not_coincident() {
    let pe = rect(-5.0, -5.0, 5.0, 5.0);
    // Lifted by a thousand tolerances.
    let (s, se) = square_at(1e-6);
    let got = intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9));
    assert!(!matches!(got, Closed::Solved(Intersection::Coincident(_))));
    // In the plane at `v = 0`, swept a little out of it.
    let line = Line::new(Point3::new(-1.0, -1.0, 0.0), Vec3::X).unwrap();
    let (s, se) = extrusion(
        &Curve::Line(line),
        ext(0.0, 2.0),
        Vec3::new(0.0, 2.0, 1e-6),
        ext(0.0, 1.0),
    );
    let got = intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9));
    assert!(!matches!(got, Closed::Solved(Intersection::Coincident(_))));
}

#[test]
fn in_the_plane_but_beside_its_extent_is_empty() {
    let (s, se) = square_at(0.0);
    let pe = rect(3.0, 3.0, 4.0, 4.0);
    let got = intersect(&s, &se, &ground(), &pe, acc(1e-9), res(1e-9));
    assert!(
        matches!(got, Closed::Solved(Intersection::Empty)),
        "{got:?}"
    );
}
