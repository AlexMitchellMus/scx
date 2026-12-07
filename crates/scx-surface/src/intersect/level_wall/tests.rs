// Written for solidcorex. Apache-2.0.
//! A level curve against the wall a screw sweeps from a level circle, against the closed
//! form (PF1917): an arc beside its own continuation's wall touches it at the shared ends
//! only, a circle crossing the wall's circle at its height, a circle on that circle over the
//! wall's window, a level line crossing it inside the window and not outside, a curve above
//! the turn, and a tilted circle left to the other routes.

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
use crate::procedural::{Screw, Sweep};
use crate::surface::Surface;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

/// The screw sweep (axis z, `pitch`, over `turn`) of the circle of radius 1 about `(5, 0, 0)`
/// in the plane z = 0 over the angles `angles`, and its extent.
fn wall(angles: Extent1d, pitch: f64, turn: Extent1d) -> (Surface, Extent2d) {
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, pitch, turn, None, res()).unwrap();
    let (g, range, _) =
        Generator::conic_arc(Point3::new(5.0, 0.0, 0.0), Vec3::X, Vec3::Y, angles).unwrap();
    let sweep = Sweep::from_generator(&g, range, m).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    (s, Extent2d::from_intervals(turn, range))
}

fn hits(c: &Curve, ce: &Extent1d, s: &Surface, se: &Extent2d) -> Vec<CurveSurfaceHit> {
    super::super::intersect_curve(c, ce, s, se, res(), &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn circle(c: Point3, r: f64) -> Curve {
    Curve::Circle(
        Circle::new(
            Frame::new(c, Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    )
}

/// Asserts the hit is a point of `kind` at `t` on the wall: its `point` the curve's at `t`,
/// and the surface's at its uv within the net's bound.
fn point_at(h: &CurveSurfaceHit, c: &Curve, s: &Surface, t: f64, kind: Contact) {
    let CurveSurfaceHit::Point {
        t: ht,
        uv,
        point,
        contact,
    } = h
    else {
        panic!("{h:?}");
    };
    assert!((ht - t).abs() <= 1e-12, "{ht} against {t}");
    assert_eq!(*contact, kind);
    assert!((*point - c.point(t)).length() <= 1e-12);
    assert!((s.point(*uv) - *point).length() <= 1e-5, "{uv:?} {point:?}");
}

#[test]
fn a_rod_s_half_rim_touches_the_wall_of_its_other_half_at_their_shared_ends_only() {
    // The rod at x = 5 milled half a turn rising 2: the front half's rim (angles 0..pi) is
    // screwed; the back half (pi..2 pi) lies on the same circle at the turn's start.
    let (s, se) = wall(ext(0.0, PI), 4.0, ext(0.0, PI));
    let c = circle(Point3::new(5.0, 0.0, 0.0), 1.0);
    let ce = ext(PI, 2.0 * PI);
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    let h = hits(&c, &ce, &s, &se);
    assert_eq!(h.len(), 2, "{h:?}");
    point_at(&h[0], &c, &s, PI, Contact::Tangent);
    point_at(&h[1], &c, &s, 2.0 * PI, Contact::Tangent);
}

#[test]
fn a_circle_on_the_wall_s_circle_at_its_height_overlaps_it_over_the_window() {
    // At a quarter turn (height 1 at pitch 4) the wall's circle is about (0, 5, 1), its
    // window the half on the side of -x (the generator's 0..pi turned a quarter).
    let (s, se) = wall(ext(0.0, PI), 4.0, ext(0.0, PI));
    let c = circle(Point3::new(0.0, 5.0, 1.0), 1.0);
    let h = hits(&c, &ext(0.0, 2.0 * PI), &s, &se);
    assert_eq!(h.len(), 1, "{h:?}");
    let CurveSurfaceHit::Overlap { t } = &h[0] else {
        panic!("{h:?}");
    };
    // The circle's angle t at the point (0, 5, 1) + (cos t, sin t, 0): the generator's 0..pi
    // turned a quarter is t in pi/2..3 pi/2.
    assert!((t.min() - FRAC_PI_2).abs() <= 1e-12, "{t:?}");
    assert!((t.max() - 3.0 * FRAC_PI_2).abs() <= 1e-12, "{t:?}");
}

#[test]
fn a_circle_beside_the_wall_s_circle_crosses_it_twice() {
    let (s, se) = wall(ext(0.0, 2.0 * PI), 4.0, ext(0.0, PI));
    let c = circle(Point3::new(0.0, 5.5, 1.0), 1.0);
    let h = hits(&c, &ext(0.0, 2.0 * PI), &s, &se);
    assert_eq!(h.len(), 2, "{h:?}");
    // |(cos t, 0.5 + sin t)| = 1: sin t = -1/4.
    let t0 = PI + fmath::asin(0.25);
    point_at(&h[0], &c, &s, t0, Contact::Crossing);
    point_at(&h[1], &c, &s, 3.0 * PI - t0, Contact::Crossing);
}

#[test]
fn a_level_line_crosses_the_wall_inside_its_window_only() {
    let (s, se) = wall(ext(0.0, PI), 4.0, ext(0.0, PI));
    let c = Curve::Line(Line::new(Point3::new(-3.0, 5.0, 1.0), Vec3::X).unwrap());
    let ce = ext(0.0, 6.0);
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    let h = hits(&c, &ce, &s, &se);
    // The wall's circle about (0, 5, 1) meets the line at x = -1 (inside the window) and at
    // x = 1 (outside it).
    assert_eq!(h.len(), 1, "{h:?}");
    point_at(&h[0], &c, &s, 2.0, Contact::Crossing);
    // Over the whole circle, both.
    let (s, se) = wall(ext(0.0, 2.0 * PI), 4.0, ext(0.0, PI));
    let h = hits(&c, &ce, &s, &se);
    assert_eq!(h.len(), 2, "{h:?}");
    point_at(&h[1], &c, &s, 4.0, Contact::Crossing);
}

#[test]
fn a_level_line_touching_the_wall_s_circle_is_one_tangent_point() {
    let (s, se) = wall(ext(0.0, 2.0 * PI), 4.0, ext(0.0, PI));
    let c = Curve::Line(Line::new(Point3::new(-3.0, 6.0, 1.0), Vec3::X).unwrap());
    let h = hits(&c, &ext(0.0, 6.0), &s, &se);
    assert_eq!(h.len(), 1, "{h:?}");
    point_at(&h[0], &c, &s, 3.0, Contact::Tangent);
}

#[test]
fn a_curve_above_the_turn_misses_and_a_tilted_circle_takes_another_route() {
    let (s, se) = wall(ext(0.0, PI), 4.0, ext(0.0, PI));
    // Height 2.5 is past the turn's 2.
    let c = circle(Point3::new(-5.0, 0.0, 2.5), 1.0);
    assert!(hits(&c, &ext(0.0, 2.0 * PI), &s, &se).is_empty());
    let tilted = Curve::Circle(
        Circle::new(
            Frame::new(Point3::new(5.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let Surface::Procedural(s_q) = &s else {
        unreachable!()
    };
    assert!(LevelWall::of(&tilted, &ext(0.0, PI), s_q).is_none());
}

fn upright(x: f64, y: f64) -> Curve {
    Curve::Line(Line::new(Point3::new(x, y, -1.0), Vec3::Z).unwrap())
}

#[test]
fn an_upright_line_through_the_generator_s_end_touches_the_wall_there() {
    // The rod's characteristic line x = 4, y = 0 passes the front rim's start at (4, 0, 0):
    // the generator's circle touches the line's circle about the axis (radius 4) there.
    let (s, se) = wall(ext(0.0, PI), 4.0, ext(0.0, PI));
    let c = upright(4.0, 0.0);
    let ce = ext(0.0, 2.0);
    assert!(crate::reads_exactly_along(&c, &ce, &s));
    let h = hits(&c, &ce, &s, &se);
    assert_eq!(h.len(), 1, "{h:?}");
    point_at(&h[0], &c, &s, 1.0, Contact::Tangent);
}

#[test]
fn an_upright_line_crosses_the_wall_where_its_circle_about_the_axis_meets_the_generator() {
    // At 5 from the axis: the generator's point (5 + cos w, sin w) with cos w = -1/10, in
    // the window 0..pi, turned through theta onto (0, 5), at the height theta 2 / pi.
    let (s, se) = wall(ext(0.0, PI), 4.0, ext(0.0, PI));
    let c = upright(0.0, 5.0);
    let ce = ext(0.0, 4.0);
    let h = hits(&c, &ce, &s, &se);
    assert_eq!(h.len(), 1, "{h:?}");
    let w = fmath::acos(-0.1);
    let (gx, gy) = (5.0 + fmath::cos(w), fmath::sin(w));
    let theta = fmath::atan2(gx * 5.0, gy * 5.0);
    point_at(&h[0], &c, &s, 1.0 + theta * 2.0 / PI, Contact::Crossing);
    // Over a whole turn of the generator both points, the second turned through more.
    let (s, se) = wall(ext(0.0, 2.0 * PI), 4.0, ext(0.0, 2.0 * PI));
    let h = hits(&c, &ext(0.0, 6.0), &s, &se);
    assert_eq!(h.len(), 2, "{h:?}");
    let theta2 = fmath::atan2(gx * 5.0, -gy * 5.0);
    point_at(&h[1], &c, &s, 1.0 + theta2 * 2.0 / PI, Contact::Crossing);
    // Beyond the generator's reach (6 from the axis), nothing.
    assert!(hits(&upright(0.0, 6.5), &ce, &s, &se).is_empty());
}
