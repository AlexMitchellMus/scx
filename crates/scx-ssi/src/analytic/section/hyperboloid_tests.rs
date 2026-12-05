// Written for solidcorex. Apache-2.0.
//! The hyperboloid's plane sections against its equation: every curve lies on the
//! surface `x^2 + y^2 = 1 + z^2` (the line `(1, t, t)` turned about `z`) and on the plane,
//! inside the extents, and runs along `n_s x n_plane`.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Procedural, Revolution, Surface};

use crate::analytic::{Contact, Intersection, intersect};

/// The hyperboloid `x^2 + y^2 = 1 + z^2` for `|z| <= 2`, a whole turn.
fn hyperboloid() -> (Surface, Extent2d) {
    let line = Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 1.0)).unwrap();
    let rev = Revolution::new(
        &Curve::Line(line),
        Extent1d::new(-2.0, 2.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
    )
    .unwrap();
    (
        Surface::Procedural(Arc::new(Procedural::new(rev).unwrap())),
        Extent2d::from_bounds(0.0, -2.0, 1.0, 2.0).unwrap(),
    )
}

fn plane(o: [f64; 3], n: [f64; 3], x: [f64; 3]) -> (Surface, Vec3, Extent2d) {
    let n = Vec3::new(n[0], n[1], n[2]);
    let f = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        n,
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    let unit = *f.z();
    (
        Surface::Plane(Plane::new(f)),
        unit,
        Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap(),
    )
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-9)).unwrap()
}

/// The section both ways round, checked; the kinds of its curves and its tangent points.
fn section(o: [f64; 3], n: [f64; 3], x: [f64; 3]) -> (Vec<&'static str>, Vec<Point3>) {
    let (h, he) = hyperboloid();
    let (p, n, pe) = plane(o, n, x);
    let mut first = None;
    for plane_first in [false, true] {
        let got = if plane_first {
            intersect(&p, &pe, &h, &he, acc(), res())
        } else {
            intersect(&h, &he, &p, &pe, acc(), res())
        };
        let Some(Intersection::Pieces { curves, points }) = got.as_solved() else {
            panic!("not pieces: {got:?}");
        };
        let mut kinds = Vec::new();
        for c in curves {
            kinds.push(match c.curve {
                Curve::Line(_) => "line",
                Curve::Circle(_) => "circle",
                Curve::Ellipse(_) => "ellipse",
                Curve::Parabola(_) => "parabola",
                Curve::Hyperbola(_) => "hyperbola",
                _ => "other",
            });
            for i in 0..=16 {
                let t = c.span.min() + c.span.length() * f64::from(i) / 16.0;
                let q = c.curve.point(t);
                let on = q.x * q.x + q.y * q.y - 1.0 - q.z * q.z;
                assert!(
                    on.abs() <= 1e-9 * (1.0 + q.z * q.z),
                    "off the surface {on} at {q:?}"
                );
                let off = (q - Point3::new(o[0], o[1], o[2])).dot(n);
                assert!(off.abs() <= 1e-9, "off the plane {off} at {q:?}");
                assert!(q.z.abs() <= 2.0 + 1e-9, "outside the heights at {q:?}");
                // `S_u x S_v` is along the gradient `(x, y, -z)` here.
                let ns = Vec3::new(q.x, q.y, -q.z);
                let along = if plane_first {
                    n.cross(ns)
                } else {
                    ns.cross(n)
                };
                let d = c.curve.point(t + 1e-6) - c.curve.point(t - 1e-6);
                assert!(d.dot(along) >= -1e-9, "against n_a x n_b at {q:?}");
            }
        }
        kinds.sort_unstable();
        let tangent: Vec<Point3> = points
            .iter()
            .filter(|p| p.contact == Contact::Tangent)
            .map(|p| p.point)
            .collect();
        match &first {
            None => first = Some((kinds, tangent)),
            Some((k, _)) => assert_eq!(*k, kinds, "the orders disagree"),
        }
    }
    first.unwrap()
}

/// Square to the axis: the circle of radius `sqrt(1 + z^2)`.
#[test]
fn a_plane_square_to_the_axis_cuts_a_circle() {
    let (kinds, _) = section([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    assert_eq!(kinds, ["circle"]);
}

/// Steeper than the asymptotic cone: an ellipse.
#[test]
fn a_gently_tilted_plane_cuts_an_ellipse() {
    let (kinds, _) = section([0.0, 0.0, 0.2], [-0.5, 0.0, 1.0], [1.0, 0.0, 0.5]);
    assert_eq!(kinds, ["ellipse"]);
}

/// Along the axis, off the waist: both branches of `y^2 - z^2 = 3/4`.
#[test]
fn a_plane_along_the_axis_cuts_both_branches_of_a_hyperbola() {
    let (kinds, _) = section([0.5, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    assert_eq!(kinds, ["hyperbola", "hyperbola"]);
}

/// The waist's tangent plane `x = 1` holds the two rulings through `(1, 0, 0)`, where it
/// touches the surface.
#[test]
fn a_tangent_plane_cuts_the_two_rulings_crossing_where_it_touches() {
    let (kinds, tangent) = section([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    assert_eq!(kinds, ["line", "line", "line", "line"]);
    assert_eq!(tangent.len(), 1);
    assert!(tangent[0].distance(Point3::new(1.0, 0.0, 0.0)) <= 1e-12);
}

/// Parallel to an asymptote: a parabola.
#[test]
fn a_plane_parallel_to_an_asymptote_cuts_a_parabola() {
    let (kinds, _) = section([0.0, 0.0, 0.3], [-1.0, 0.0, 1.0], [1.0, 0.0, 1.0]);
    assert_eq!(kinds, ["parabola"]);
}

/// Through the waist's centre along an asymptote: the parallel rulings `y = +-1`.
#[test]
fn a_plane_through_the_centre_along_an_asymptote_cuts_two_parallel_rulings() {
    let (kinds, tangent) = section([0.0, 0.0, 0.0], [-1.0, 0.0, 1.0], [1.0, 0.0, 1.0]);
    assert_eq!(kinds, ["line", "line"]);
    assert!(tangent.is_empty());
}
