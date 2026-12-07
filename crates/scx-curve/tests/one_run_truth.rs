// Written for solidcorex. Apache-2.0.
//! `Curve::one_run` (research 88, curve port slice 19, the pin's WR-647 `touch_is_alone` and
//! `conic_parts`) on curves whose contacts are known in closed form, and `Curve::meetings`
//! proving a touch it used to only find. The pin's certificates have no unit tests of their
//! own; these are new.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

use scx_curve::{Circle, Curve, Ellipse, Line, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn line(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

/// The unit circle about the origin in the xy plane.
fn circle() -> Curve {
    Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap())
}

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

#[test]
fn a_circle_bends_away_from_its_tangent_line() {
    // y = 1 touches the top: across it the circle's offset is convex over any arc of less
    // than a half turn about the top, and not over a whole turn
    let top = line(p(-2.0, 1.0), p(2.0, 1.0));
    let c = circle();
    assert!(top.one_run(&c, ext(FRAC_PI_4, 3.0 * FRAC_PI_4)));
    assert!(top.one_run(&c, ext(0.1, 3.0)));
    assert!(!top.one_run(&c, ext(0.0, TAU)));
    // the line's offset from the circle's quadratic, x², turns at the touch
    assert!(!c.one_run(&top, ext(0.0, 1.0)));
}

#[test]
fn a_line_crossing_a_circle_moves_through_its_quadratic_once() {
    // a line at a small angle through the circle near (1, 0): G = x² + y² − 1 along it
    // grows all the way over its part outside the middle
    let l = line(p(0.5, -0.05), p(1.5, 0.05));
    let c = circle();
    assert!(c.one_run(&l, ext(0.0, 1.0)));
    // a chord through the middle: G falls, then grows
    let chord = line(p(-2.0, 0.0), p(2.0, 0.0));
    assert!(!c.one_run(&chord, ext(0.0, 1.0)));
    assert!(c.one_run(&chord, ext(0.6, 1.0)));
}

#[test]
fn two_lines_prove_nothing() {
    let a = line(p(0.0, 0.0), p(1.0, 0.0));
    let b = line(p(0.0, 0.1), p(1.0, 0.0));
    assert!(!a.one_run(&b, ext(0.0, 1.0)));
    assert!(!a.one_run(&b, ext(1.0, 1.0)));
}

#[test]
fn a_line_touching_a_circle_is_proved_one_meeting() {
    let top = line(p(-2.0, 1.0), p(2.0, 1.0));
    let c = circle();
    for (x, xo, y, yo) in [
        (&c, ext(0.0, TAU), &top, ext(0.0, 1.0)),
        (&top, ext(0.0, 1.0), &c, ext(0.0, TAU)),
    ] {
        let m = x
            .meetings(xo, y, yo, 1e-6, &mut Budget::new(1 << 20), &Stop::new())
            .unwrap();
        assert!(m.proved, "{m:?}");
        assert_eq!(m.meets.len(), 1, "{m:?}");
        let Meeting::Point { t, .. } = m.meets[0] else {
            panic!("{m:?}")
        };
        let on_circle = if std::ptr::eq(x, &c) { t[0] } else { t[1] };
        assert!((on_circle - FRAC_PI_2).abs() < 1e-2, "{m:?}");
    }
}

#[test]
fn bad_ranges_prove_nothing() {
    let c = circle();
    let l = line(p(0.0, 0.0), p(1.0, 1.0));
    assert!(!c.one_run(&l, ext(0.0, 0.0)));
    if let Some(e) = Extent1d::new(0.0, f64::INFINITY) {
        assert!(!c.one_run(&l, e));
    }
}

/// The ellipse of half axes 2 (along x) and 1 about `(0, y)` in the xy plane.
fn ellipse_at(y: f64) -> Curve {
    let f = Frame::new(Point3::new(0.0, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    Curve::Ellipse(
        Ellipse::new(
            f,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    )
}

#[test]
fn two_ellipses_touching_are_one_touch() {
    // About the origin and about (0, 2): they touch at (0, 1), the second's bottom (3 pi / 2),
    // where G of the first, x² / 4 + y² − 1, is least along the second, zero, and convex.
    let (a, b) = (ellipse_at(0.0), ellipse_at(2.0));
    let bottom = 3.0 * FRAC_PI_2;
    assert!(!a.one_run(&b, ext(bottom - 0.3, bottom + 0.3)));
    assert!(a.one_touch(&b, ext(bottom - 0.3, bottom + 0.3), 1e-6));
    assert!(b.one_touch(&a, ext(FRAC_PI_2 - 0.3, FRAC_PI_2 + 0.3), 1e-6));
    // Not over a whole turn, and not for a reach not above zero.
    assert!(!a.one_touch(&b, ext(0.0, TAU), 1e-6));
    assert!(!a.one_touch(&b, ext(bottom - 0.3, bottom + 0.3), 0.0));
    // About (0, 1.5) the second crosses the first twice near its bottom: G dips to -0.75 at
    // (0, 0.5), below any small reach's bound, so the two crossings are not one touch.
    let c = ellipse_at(1.5);
    assert!(!a.one_touch(&c, ext(bottom - 0.8, bottom + 0.8), 1e-6));
    // Two lines are no conic.
    let l = line(p(0.0, 0.0), p(1.0, 0.0));
    assert!(!l.one_touch(&b, ext(bottom - 0.3, bottom + 0.3), 1e-6));
    // The meetings prove the touch is their one meeting, at (0, 1).
    let m = a
        .meetings(
            ext(0.0, TAU),
            &b,
            ext(0.0, TAU),
            1e-6,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap();
    assert!(m.proved, "{m:?}");
    assert_eq!(m.meets.len(), 1, "{m:?}");
    let Meeting::Point { t, .. } = m.meets[0] else {
        panic!("{m:?}")
    };
    assert!(a.point(t[0]).distance(p(0.0, 1.0)) < 1e-6, "{m:?}");
}
