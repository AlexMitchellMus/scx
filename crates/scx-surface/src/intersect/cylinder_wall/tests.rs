// Written for solidcorex. Apache-2.0.
//! A circle against the wall a screw sweeps from a line along its axis, against the closed
//! form (PF1917): the half rod's end rim touching the wall of its flat face's inner edge at
//! their corner, a circle crossing the wall twice, and a circle about the axis left to the
//! other routes.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_curve::{Circle, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;

use super::*;
use crate::intersect::Contact;
use crate::procedural::{Screw, Sweep};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

/// The screw sweep (axis z, pitch 4, a quarter turn) of the line down from `(2.5, 0, 1)` over
/// `v` in -1..1, and its extent.
fn wall() -> (Surface, Extent2d) {
    let turn = Extent1d::new(0.0, FRAC_PI_2).unwrap();
    let range = Extent1d::new(-1.0, 1.0).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 4.0, turn, None, res()).unwrap();
    let line = Line::new(Point3::new(2.5, 0.0, 1.0), -Vec3::Z).unwrap();
    let sweep = Sweep::new(&Curve::Line(line), range, m).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    (s, Extent2d::from_intervals(turn, range))
}

fn circle(c: Point3, x: Vec3, r: f64) -> Curve {
    Curve::Circle(
        Circle::new(
            Frame::new(c, Vec3::Z, x).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    )
}

fn hits(c: &Curve, ce: &Extent1d, s: &Surface, se: &Extent2d) -> Vec<CurveSurfaceHit> {
    intersect_curve(c, ce, s, se, res(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn the_half_rod_s_end_rim_touches_the_inner_edge_s_wall_at_their_corner_only() {
    // The rim of radius 0.5 about (0, 3, 3), its x along y: at t = pi it is (0, 2.5, 3), the
    // top of the wall's end ruling (a quarter turn, risen 1), where it touches the wall's
    // cylinder of radius 2.5 from inside.
    let (s, se) = wall();
    let c = circle(Point3::new(0.0, 3.0, 3.0), Vec3::Y, 0.5);
    let ce = Extent1d::new(PI, 2.0 * PI).unwrap();
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    let h = hits(&c, &ce, &s, &se);
    assert_eq!(h.len(), 1, "{h:?}");
    let CurveSurfaceHit::Point {
        t,
        uv,
        point,
        contact,
    } = h[0]
    else {
        panic!("{h:?}");
    };
    assert!((t - PI).abs() <= 1e-9, "{t}");
    assert_eq!(contact, Contact::Tangent);
    assert!(
        (uv.x - FRAC_PI_2).abs() <= 1e-12 && (uv.y + 1.0).abs() <= 1e-12,
        "{uv:?}"
    );
    assert!((s.point(uv) - point).length() <= 1e-5);
}

#[test]
fn a_circle_across_the_wall_s_cylinder_crosses_the_wall_where_the_wall_holds_it() {
    let (s, se) = wall();
    // About (2.5, 0) at the height 1.5: the cylinder of radius 2.5 meets it twice, at the
    // angles +-phi about the axis with 2.5 cos phi = 2.5 - 0.05; the one at -phi is before the
    // turn's start, the one at +phi on the wall where 1.5 = 1 + phi 2 / pi - v.
    let c = circle(Point3::new(2.5, 0.0, 1.5), Vec3::X, 0.5);
    let ce = Extent1d::new(0.0, 2.0 * PI).unwrap();
    let h = hits(&c, &ce, &s, &se);
    assert_eq!(h.len(), 1, "{h:?}");
    let CurveSurfaceHit::Point {
        uv, point, contact, ..
    } = h[0]
    else {
        panic!("{h:?}");
    };
    assert_eq!(contact, Contact::Crossing);
    assert!(((point - Point3::ORIGIN).length_squared() - 2.5 * 2.5 - 1.5 * 1.5).abs() <= 1e-12);
    assert!(point.y > 0.0);
    assert!((s.point(uv) - point).length() <= 1e-5, "{uv:?} {point:?}");
    // A circle about the axis lies on the cylinder: not this route.
    let about = circle(Point3::new(0.0, 0.0, 1.5), Vec3::X, 2.5);
    let Surface::Procedural(q) = &s else {
        unreachable!()
    };
    assert!(CylinderWall::of(&about, q).is_none());
}

#[test]
fn a_slanted_ellipse_touching_the_wall_s_cylinder_at_its_ruling_touches_the_wall_there() {
    // The slanted rod's rim shape: about (3, 0, 1) in the plane through -x and (0, cos, sin)
    // for 15 degrees, semi-diameters 0.5 along -x and 0.6 along the other: at t = 0 it is
    // (2.5, 0, 1), on the wall's ruling at the turn's start, nearer the axis than any other
    // of its points, so it touches the wall's cylinder there from outside, and only there.
    let (s, se) = wall();
    let (sn, cs) = fmath::sin_cos(15f64.to_radians());
    let f = Frame::new(
        Point3::new(3.0, 0.0, 1.0),
        Vec3::new(0.0, sn, -cs),
        -Vec3::X,
    )
    .unwrap();
    let c = Curve::Ellipse(
        scx_curve::Ellipse::new(
            f,
            Length::from_mm(0.5),
            Length::from_mm(0.6),
            Sense::Forward,
        )
        .unwrap(),
    );
    let ce = Extent1d::new(-FRAC_PI_2, FRAC_PI_2).unwrap();
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    let h = hits(&c, &ce, &s, &se);
    assert_eq!(h.len(), 1, "{h:?}");
    let CurveSurfaceHit::Point { t, uv, contact, .. } = h[0] else {
        panic!("{h:?}");
    };
    assert!(t.abs() <= 1e-6, "{t}");
    assert_eq!(contact, Contact::Tangent);
    assert!(uv.x.abs() <= 1e-9 && uv.y.abs() <= 1e-9, "{uv:?}");
    // an ellipse centred on the axis is left to the other routes
    let about = Frame::new(
        Point3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, sn, -cs),
        -Vec3::X,
    )
    .unwrap();
    let e = Curve::Ellipse(
        scx_curve::Ellipse::new(
            about,
            Length::from_mm(2.5),
            Length::from_mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let Surface::Procedural(q) = &s else {
        panic!("a procedural wall")
    };
    assert!(CylinderWall::of(&e, q).is_none());
}
