// Written for solidcorex. Apache-2.0.
//! Truth tests for solidcore ops-level nearest-point rows (research 81 §51, TP-ops-a), against
//! closed forms: a line's foot is the perpendicular's, or its end when the foot lies past it
//! (reported as outside the domain, not moved); a circle's foot is on the ray from its centre
//! at the query's angle, in radians from the frame's x axis; a query that is not finite gives
//! a foot of NaN and never a panic or a finite lie.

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

use scx_curve::{Circle, Inversion, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn unit(domain_hi: f64) -> (Line, Extent1d) {
    let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(10.0, 0.0, 0.0)).unwrap();
    (line, Extent1d::new(0.0, domain_hi).unwrap())
}

/// A line of direction `(10, 0, 0)` over `t` in `[0, 1]` runs from the origin to `(10, 0, 0)`.
/// From `(4, 3, 0)` the foot is the perpendicular's at `t = 0.4`, 3 away; from `(15, 3, 0)` the
/// foot is at `t = 1.5`, outside the domain, and clamping it to the end gives the end at
/// distance `hypot(5, 3)`.
#[test]
fn a_line_is_nearest_at_the_foot_of_the_perpendicular_or_its_end() {
    let (line, dom) = unit(1.0);
    let Inversion::Inside(f) = line.invert(Point3::new(4.0, 3.0, 0.0), Some(&dom)) else {
        panic!("inside")
    };
    assert!(
        (f.at - 0.4).abs() <= 1e-15 && (f.distance - 3.0).abs() <= 1e-15,
        "{f:?}"
    );
    assert!((f.point.x - 4.0).abs() <= 1e-14 && f.point.y == 0.0);
    let Inversion::Outside(past) = line.invert(Point3::new(15.0, 3.0, 0.0), Some(&dom)) else {
        panic!("outside")
    };
    assert!(
        (past.at - 1.5).abs() <= 1e-15,
        "the foot is not moved: {past:?}"
    );
    let end = Point3::new(10.0, 0.0, 0.0);
    let q = Point3::new(15.0, 3.0, 0.0);
    // the end of the domain is the nearest point inside it
    let at_end = line.point(dom.max());
    assert_eq!(at_end, end);
    assert!(((q - end).length() - 5.0_f64.hypot(3.0)).abs() <= 1e-14);
    // a query on the line, and one before its start, are at their own parameters
    let Inversion::Inside(on) = line.invert(Point3::new(7.0, 0.0, 0.0), Some(&dom)) else {
        panic!()
    };
    assert!((on.at - 0.7).abs() <= 1e-15 && on.distance == 0.0);
    assert!(matches!(
        line.invert(Point3::new(-3.0, 1.0, 0.0), Some(&dom)),
        Inversion::Outside(f) if (f.at + 0.3).abs() <= 1e-15
    ));
}

fn circle10() -> Circle {
    Circle::new(
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(10.0),
        Sense::Forward,
    )
    .unwrap()
}

/// A circle of radius 10 about the origin: from `(12, 16, 0)` the foot is `(6, 8, 0)`, 10 away,
/// at the angle `atan2(16, 12)` in radians; from below the plane the distance is the hypotenuse
/// and the angle is the projection's, taken in `[0, 2 pi)`.
#[test]
fn a_circle_is_nearest_along_the_radius_in_radians() {
    let c = circle10();
    let f = c.invert(Point3::new(12.0, 16.0, 0.0), None).into_foot();
    assert!((f.at - 16.0_f64.atan2(12.0)).abs() <= 1e-14, "{f:?}");
    assert!(
        (f.point.x - 6.0).abs() <= 1e-12 && (f.point.y - 8.0).abs() <= 1e-12,
        "{f:?}"
    );
    assert!((f.distance - 10.0).abs() <= 1e-12);
    let g = c.invert(Point3::new(0.0, -20.0, 3.0), None).into_foot();
    assert!((g.at - 1.5 * core::f64::consts::PI).abs() <= 1e-12, "{g:?}");
    assert!((g.distance - 10.0_f64.hypot(3.0)).abs() <= 1e-12, "{g:?}");
    // every query round the circle: the foot is on the ray through the query, at the angle
    for k in 0..24 {
        let a = f64::from(k) * 0.26 + 0.05;
        let r = 3.0 + f64::from(k);
        let f = c
            .invert(Point3::new(r * a.cos(), r * a.sin(), 0.0), None)
            .into_foot();
        assert!((f.at - a).abs() <= 1e-12, "{a}: {f:?}");
        assert!((f.distance - (r - 10.0).abs()).abs() <= 1e-12, "{a}: {f:?}");
    }
}

/// A query with a coordinate that is not finite gives a foot of NaN: no panic and no number
/// that looks like an answer.
#[test]
fn a_query_that_is_not_finite_gives_no_number() {
    let (line, dom) = unit(1.0);
    let c = circle10();
    for p in [
        Point3::new(f64::NAN, 0.0, 0.0),
        Point3::new(0.0, f64::INFINITY, 0.0),
        Point3::new(0.0, 0.0, f64::NEG_INFINITY),
    ] {
        let f = line.invert(p, Some(&dom)).into_foot();
        assert!(
            f.distance.is_nan() || f.distance.is_infinite(),
            "{p:?}: {f:?}"
        );
        assert!(!f.distance.is_finite(), "{p:?}: {f:?}");
        let g = c.invert(p, None).into_foot();
        assert!(!g.distance.is_finite(), "{p:?}: {g:?}");
    }
}
