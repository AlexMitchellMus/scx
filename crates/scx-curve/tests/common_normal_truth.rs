// Written for solidcorex. Apache-2.0.
//! Common normals of two curves (research 88, curve port slice 12), against closed forms.
//! The pin has no unit test of `global_curve_solve`'s `Normalize`; these are new.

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

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_curve::{Circle, CommonNormal, Curve, Line, PropertyError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

const TOL: f64 = 1e-9;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn segment(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

fn circle(r: f64) -> Curve {
    let xy = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Curve::Circle(Circle::new(xy, Length::from_mm(r), Sense::Forward).unwrap())
}

fn normals(a: &Curve, ia: Extent1d, b: &Curve, ib: Extent1d) -> Vec<CommonNormal> {
    a.common_normals(ia, b, ib, TOL, &mut Budget::new(1 << 20), &Stop::new())
        .unwrap()
}

/// The gap at a proved answer is square to both curves.
fn square_to_both(a: &Curve, b: &Curve, n: &CommonNormal) {
    let ja = a.jet::<1>(n.at[0], scx_nurbs::Approach::Above);
    let jb = b.jet::<1>(n.at[1], scx_nurbs::Approach::Above);
    let w = ja.point - jb.point;
    let scale = 1.0 + w.length();
    assert!(
        w.dot(ja.d[0]).abs() <= 1e-9 * scale * ja.d[0].length(),
        "{n:?}"
    );
    assert!(
        w.dot(jb.d[0]).abs() <= 1e-9 * scale * jb.d[0].length(),
        "{n:?}"
    );
}

#[test]
fn skew_segments_have_one_common_normal() {
    let a = segment(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let b = segment(p(2.0, -1.0, 3.0), p(2.0, 1.0, 3.0));
    let r = normals(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0));
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved);
    assert!(
        (r[0].at[0] - 0.5).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12,
        "{r:?}"
    );
}

#[test]
fn crossing_segments_are_normal_where_they_cross() {
    let a = segment(p(-1.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let b = segment(p(0.25, -1.0, 0.0), p(0.25, 1.0, 0.0));
    let r = normals(&a, ext(0.0, 1.0), &b, ext(0.0, 1.0));
    assert_eq!(r.len(), 1, "{r:?}");
    assert!(r[0].proved);
    assert!((r[0].at[0] - 0.625).abs() < 1e-12 && (r[0].at[1] - 0.5).abs() < 1e-12);
}

#[test]
fn a_circle_and_a_line_beside_it_have_two() {
    let c = circle(1.0);
    let l = segment(p(-2.0, 3.0, 0.0), p(2.0, 3.0, 0.0));
    let r = normals(&c, ext(0.0, TAU), &l, ext(0.0, 1.0));
    assert_eq!(r.len(), 2, "{r:?}");
    for n in &r {
        assert!(n.proved, "{n:?}");
        square_to_both(&c, &l, n);
        assert!((n.at[1] - 0.5).abs() < 1e-12, "{n:?}");
    }
    assert!((r[0].at[0] - FRAC_PI_2).abs() < 1e-12);
    assert!((r[1].at[0] - 3.0 * FRAC_PI_2).abs() < 1e-12);
}

#[test]
fn a_cubic_and_a_line() {
    let n = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, -1.0, 0.0],
            [3.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let c = Curve::Nurbs(Arc::new(n));
    // a line along x above the cubic: the normals are at the cubic's two flat points
    // (y' = 0), each straight above
    let l = segment(p(-1.0, 2.0, 0.0), p(4.0, 2.0, 0.0));
    let r = normals(&c, ext(0.0, 1.0), &l, ext(0.0, 1.0));
    assert_eq!(r.len(), 2, "{r:?}");
    // y(s) = 3s(1-s)(1-2s): y' = 3 - 18s + 18s² = 0 at s = (3 ± √3) / 6
    let roots = [(3.0 - 3f64.sqrt()) / 6.0, (3.0 + 3f64.sqrt()) / 6.0];
    for (n, s) in r.iter().zip(roots) {
        assert!(n.proved, "{n:?}");
        square_to_both(&c, &l, n);
        assert!((n.at[0] - s).abs() < 1e-9, "{n:?}");
    }
}

#[test]
fn concentric_circles_run_out_of_budget() {
    let (a, b) = (circle(1.0), circle(3.0));
    let r = a.common_normals(
        ext(0.0, TAU),
        &b,
        ext(0.0, TAU),
        TOL,
        &mut Budget::new(2000),
        &Stop::new(),
    );
    assert!(matches!(r, Err(PropertyError::Exhausted(_))), "{r:?}");
}
