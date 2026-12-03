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

/// A rational quadratic in the plane `y = 0` (a quarter circle of radius 2 about the origin)
/// swept along a leaning `E` over `v` in `[-1, 3]`.
fn leaning_arc() -> (NurbsCurve<3>, Vec3, Surface, Extent2d) {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(
        k,
        vec![[2.0, 0.0, 0.0], [2.0, 0.0, 2.0], [0.0, 0.0, 2.0]],
        Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap();
    let along = Vec3::new(0.3, 1.0, -0.2);
    let (s, se) = extrusion(
        &Curve::Nurbs(Arc::new(c.clone())),
        ext(0.0, 1.0),
        along,
        ext(-1.0, 3.0),
    );
    (c, along, s, se)
}

/// The plane `y = h`, its normal `-y`.
fn wall_at(h: f64) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, h, 0.0), Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap(),
    ))
}

fn one_curve(got: Closed<Intersection>) -> super::super::IntersectionCurve {
    match got {
        Closed::Solved(Intersection::Pieces { mut curves, points }) => {
            assert_eq!((curves.len(), points.len()), (1, 0));
            curves.pop().unwrap()
        }
        other => panic!("not one curve: {other:?}"),
    }
}

#[test]
fn a_plane_across_the_sweep_cuts_the_generator_carried_along_it() {
    // Truth: the section of `G(u) + v E` by `y = h` is `G(u) + (h / E_y) E`, every `u`.
    let (c, along, s, se) = leaning_arc();
    let h = 1.5;
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let got = one_curve(intersect(&s, &se, &wall_at(h), &pe, acc(1e-6), res(1e-6)));
    assert_eq!(got.contact, super::super::Contact::Transversal);
    let Curve::Nurbs(n) = &got.curve else {
        panic!("{:?}", got.curve)
    };
    let (a, b) = (got.span.min(), got.span.max());
    assert_eq!(b - a, 1.0);
    let reversed = a < 0.0;
    for i in 0..=8 {
        let t = f64::from(i) / 8.0;
        let u = if reversed { -t } else { t };
        let g = c.point(t, scx_nurbs::Approach::Above).unwrap();
        let want = Point3::new(g[0], g[1], g[2]) + along * (h / along.y);
        let p = n.point(u, scx_nurbs::Approach::Above).unwrap();
        assert!(
            (Point3::new(p[0], p[1], p[2]) - want).length() < 1e-12,
            "{t}"
        );
    }
    // The curve runs along `n_s x n_plane`, `n_s = G' x E`, the surface first.
    let [_, d] = n
        .derivs::<2>(0.5 * (a + b), scx_nurbs::Approach::Above)
        .unwrap();
    let side = [scx_nurbs::Approach::Above; 2];
    let ns = s.normal(Point2::new(0.5, h / along.y), side).unwrap();
    let np = Vec3::new(0.0, -1.0, 0.0);
    assert!(Vec3::from(d).dot(Vec3::from(ns).cross(np)) > 0.0);
}

#[test]
fn the_plane_first_runs_the_cut_the_other_way() {
    let (_, _, s, se) = leaning_arc();
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let first = one_curve(intersect(&s, &se, &wall_at(1.5), &pe, acc(1e-6), res(1e-6)));
    let second = one_curve(intersect(&wall_at(1.5), &pe, &s, &se, acc(1e-6), res(1e-6)));
    assert_eq!(first.span.min(), -second.span.max());
}

#[test]
fn a_plane_past_the_sweep_meets_nothing_and_one_through_its_end_stays_general() {
    let (_, _, s, se) = leaning_arc();
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    // `v` reaches 3 at `y = 3`: the plane `y = 4` is a whole unit away.
    let got = intersect(&s, &se, &wall_at(4.0), &pe, acc(1e-6), res(1e-6));
    assert!(
        matches!(got, Closed::Solved(Intersection::Empty)),
        "{got:?}"
    );
    // A plane extent that cuts the section leaves it to the general method.
    let small = rect(-10.0, -10.0, 1.0, 10.0);
    let got = intersect(&s, &se, &wall_at(1.5), &small, acc(1e-6), res(1e-6));
    assert!(matches!(got, Closed::General), "{got:?}");
}

#[test]
fn a_ruled_net_of_two_rows_one_vector_apart_is_cut_as_its_extrusion() {
    // The arc's net with a second row `4 E` along, over `v` in `[0, 1]`: the extrusion
    // `G(u) + 4 v E`, cut by `y = 1.5` at `G(u) + (1.5 / E_y) E`, as the procedural one is.
    let (c, along, s, se) = leaning_arc();
    let d = along * 4.0;
    let pts: Vec<[f64; 3]> = c
        .points()
        .iter()
        .flat_map(|p| [*p, [p[0] + d.x, p[1] + d.y, p[2] + d.z]])
        .collect();
    let w: Vec<f64> = c.weights().unwrap().iter().flat_map(|&w| [w, w]).collect();
    let net = scx_nurbs_surface::NurbsSurface::new(
        c.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(3, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(3, 2, w).unwrap()),
    )
    .unwrap();
    let ruled = Surface::Nurbs(Arc::new(net));
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let unit = rect(0.0, 0.0, 1.0, 1.0);
    let want = one_curve(intersect(&s, &se, &wall_at(1.5), &pe, acc(1e-6), res(1e-6)));
    let got = one_curve(intersect(
        &ruled,
        &unit,
        &wall_at(1.5),
        &pe,
        acc(1e-6),
        res(1e-6),
    ));
    assert_eq!(got.span, want.span);
    let (Curve::Nurbs(a), Curve::Nurbs(b)) = (&got.curve, &want.curve) else {
        panic!("{got:?}")
    };
    for (p, q) in a.points().iter().zip(b.points()) {
        for k in 0..3 {
            assert!((p[k] - q[k]).abs() < 1e-12);
        }
    }
    // One row bent off the vector by more than the tolerance: not an extrusion.
    let mut bent = ruled_points(&c, d);
    bent[3][0] += 1e-3;
    let net = scx_nurbs_surface::NurbsSurface::new(
        c.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs_surface::Net::new(3, 2, bent).unwrap(),
        None,
    )
    .unwrap();
    let got = intersect(
        &Surface::Nurbs(Arc::new(net)),
        &unit,
        &wall_at(1.5),
        &pe,
        acc(1e-6),
        res(1e-6),
    );
    assert!(matches!(got, Closed::General), "{got:?}");
}

fn ruled_points(c: &NurbsCurve<3>, d: Vec3) -> Vec<[f64; 3]> {
    c.points()
        .iter()
        .flat_map(|p| [*p, [p[0] + d.x, p[1] + d.y, p[2] + d.z]])
        .collect()
}
