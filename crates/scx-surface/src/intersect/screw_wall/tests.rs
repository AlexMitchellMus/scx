// Written for solidcorex. Apache-2.0.
//! A line against the wall a screw sweeps from a line square to or along its axis, against
//! the closed form: touches and crossings at the corners of a screwed box's walls, crossings a
//! whole turn apart, misses, level lines crossing a ruling, lines on the wall's cylinder, and
//! lines the route leaves to the others (PF1577).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;

use super::*;
use crate::procedural::{Screw, Sweep};
use crate::surface::Surface;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

/// The screw sweep (axis z, `pitch`) of `o + d v` for `v` in `range` over `turn`, and its
/// extent.
fn wall(o: Point3, d: Vec3, range: Extent1d, pitch: f64, turn: Extent1d) -> (Surface, Extent2d) {
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, pitch, turn, None, res()).unwrap();
    let sweep = Sweep::new(&Curve::Line(Line::new(o, d).unwrap()), range, m).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    (s, Extent2d::from_intervals(turn, range))
}

fn hits(c: &Curve, ce: &Extent1d, s: &Surface, se: &Extent2d) -> Vec<CurveSurfaceHit> {
    super::super::intersect_curve(c, ce, s, se, res(), &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

fn upright(x: f64, y: f64) -> Curve {
    Curve::Line(Line::new(Point3::new(x, y, 0.0), Vec3::Z).unwrap())
}

fn unit() -> Extent1d {
    Extent1d::new(0.0, 1.0).unwrap()
}

#[test]
fn a_box_s_upright_edge_touches_its_top_edge_s_wall_at_the_corner_only() {
    // The box 2..3 x 0..1 x 0..1 screwed one radian about z at pitch 2: the wall of its top
    // edge x = 2, z = 1 (run from y = 1 to y = 0) starts at the corner (2, 0, 1), where the
    // upright edge x = 2, y = 0 ends. The edge lies in the wall's tangent plane there.
    let (s, se) = wall(Point3::new(2.0, 1.0, 1.0), -Vec3::Y, unit(), 2.0, unit());
    let c = upright(2.0, 0.0);
    assert!(crate::reads_exactly_along(&c, &unit(), &s));
    let h = hits(&c, &unit(), &s, &se);
    assert_eq!(
        h,
        vec![CurveSurfaceHit::Point {
            t: 1.0,
            uv: Point2::new(0.0, 1.0),
            point: Point3::new(2.0, 0.0, 1.0),
            contact: Contact::Tangent,
        }]
    );
    // Below the corner the edge is clear of the wall: the wall rises from z = 1.
    let low = Extent1d::new(0.0, 0.9).unwrap();
    assert!(hits(&c, &low, &s, &se).is_empty());
}

#[test]
fn a_turned_box_s_upright_edge_still_touches_its_top_edge_s_wall_at_the_corner() {
    // The box of the test above, turned -120 degrees about z first (as brep-bench's runner
    // turns a bar by an edit before screwing it): the corner now lies on the circle the
    // generator's line turns about only to the rounding, which moves the roots' half angle
    // `acos(d0 / rho)` by about its square root. The touch is read from `rho - |d0|`.
    let (sa, ca) = fmath::sin_cos((-120f64).to_radians());
    let turn = |x: f64, y: f64| (x * ca - y * sa, x * sa + y * ca);
    let (ox, oy) = turn(2.0, 1.0);
    let (dx, dy) = turn(0.0, -1.0);
    let (cx, cy) = turn(2.0, 0.0);
    let (s, se) = wall(
        Point3::new(ox, oy, 1.0),
        Vec3::new(dx, dy, 0.0),
        unit(),
        2.0,
        unit(),
    );
    let c = upright(cx, cy);
    assert!(crate::reads_exactly_along(&c, &unit(), &s));
    let h = hits(&c, &unit(), &s, &se);
    let [
        CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact,
        },
    ] = h.as_slice()
    else {
        panic!("{h:?}");
    };
    assert_eq!(*contact, Contact::Tangent);
    assert!((t - 1.0).abs() <= 1e-12 && uv.x.abs() <= 1e-12 && (uv.y - 1.0).abs() <= 1e-12);
    assert!(
        (*point - Point3::new(cx, cy, 1.0)).length() <= 1e-12,
        "{point:?}"
    );
    let low = Extent1d::new(0.0, 0.9).unwrap();
    assert!(hits(&c, &low, &s, &se).is_empty());
}

#[test]
fn an_upright_line_crossing_a_wall_is_left_to_the_net() {
    // The radial generator x in 1..2 at z = 0, two turns at pitch 6: the line x = 0, y = 1.5
    // crosses the wall a quarter turn on. Only a touch (the roots a turn meeting) is read in
    // closed form; a crossing stays with the net, as the Boolean reads it at the wall's edges.
    let turn = Extent1d::new(0.0, 4.0 * PI).unwrap();
    let range = Extent1d::new(1.0, 2.0).unwrap();
    let (s, _) = wall(Point3::ORIGIN, Vec3::X, range, 6.0, turn);
    let c = upright(0.0, 1.5);
    let ce = Extent1d::new(-10.0, 20.0).unwrap();
    assert!(!crate::reads_exactly_along(&c, &ce, &s));
}

#[test]
fn an_upright_line_inside_the_generator_s_reach_misses_the_wall() {
    // The generator y = 1 (x in -2..2) keeps 1 from the axis: the line at 0.5 never meets it.
    let turn = Extent1d::new(0.0, 4.0 * PI).unwrap();
    let range = Extent1d::new(0.0, 4.0).unwrap();
    let (s, se) = wall(Point3::new(-2.0, 1.0, 0.0), Vec3::X, range, 6.0, turn);
    let ce = Extent1d::new(-10.0, 20.0).unwrap();
    assert!(hits(&upright(0.5, 0.0), &ce, &s, &se).is_empty());
}

#[test]
fn other_lines_and_generators_are_left_to_the_other_routes() {
    let turn = Extent1d::new(0.0, PI).unwrap();
    let (s, _) = wall(Point3::new(1.0, 0.0, 0.0), Vec3::X, unit(), 6.0, turn);
    let Surface::Procedural(q) = &s else { panic!() };
    // A slanted line, a line on the axis, and a level line along the ruling at its height.
    let slant =
        Curve::Line(Line::new(Point3::new(3.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 1.0)).unwrap());
    assert!(ScrewWall::of(&slant, &unit(), q).is_none());
    assert!(ScrewWall::of(&upright(0.0, 0.0), &unit(), q).is_none());
    let along = Curve::Line(Line::new(Point3::new(0.0, 0.0, 1.5), Vec3::Y).unwrap());
    assert!(ScrewWall::of(&along, &unit(), q).is_none());
    // A generator not square to the axis.
    let (s, _) = wall(
        Point3::new(1.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 1.0),
        unit(),
        6.0,
        turn,
    );
    let Surface::Procedural(q) = &s else { panic!() };
    assert!(ScrewWall::of(&upright(3.0, 0.0), &unit(), q).is_none());
    // A line along the axis against a generator along it.
    let (s, _) = wall(Point3::new(2.0, 0.0, 0.0), Vec3::Z, unit(), 6.0, turn);
    let Surface::Procedural(q) = &s else { panic!() };
    assert!(ScrewWall::of(&upright(3.0, 0.0), &unit(), q).is_none());
}

#[test]
fn a_box_s_top_edge_crosses_its_front_top_edge_s_wall_at_the_corner_only() {
    // The box of the touch test: the wall of the front top edge y = 0, z = 1 (x from 2 to 3)
    // starts on that edge; the top edge x = 2, z = 1 meets it at the corner (2, 0, 1) only,
    // where it crosses it at a small angle (the wall rises at 1 / pi per radian over 2).
    let (s, se) = wall(Point3::new(2.0, 0.0, 1.0), Vec3::X, unit(), 2.0, unit());
    let c = Curve::Line(Line::new(Point3::new(2.0, 0.0, 1.0), Vec3::Y).unwrap());
    assert!(crate::reads_exactly_along(&c, &unit(), &s));
    assert_eq!(
        hits(&c, &unit(), &s, &se),
        vec![CurveSurfaceHit::Point {
            t: 0.0,
            uv: Point2::new(0.0, 0.0),
            point: Point3::new(2.0, 0.0, 1.0),
            contact: Contact::Crossing,
        }]
    );
}

#[test]
fn a_level_line_crosses_the_ruling_at_its_height() {
    // The radial wall of the crossing test: at height 1.5 only the ruling a quarter turn on,
    // x = 0, y in 1..2. The line y = 1.5 along x crosses it at x = 0; the line y = 3 misses.
    let turn = Extent1d::new(0.0, 4.0 * PI).unwrap();
    let range = Extent1d::new(1.0, 2.0).unwrap();
    let (s, se) = wall(Point3::ORIGIN, Vec3::X, range, 6.0, turn);
    let ce = Extent1d::new(0.0, 10.0).unwrap();
    let c = Curve::Line(Line::new(Point3::new(-5.0, 1.5, 1.5), Vec3::X).unwrap());
    let h = hits(&c, &ce, &s, &se);
    let [
        CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact,
        },
    ] = h[..]
    else {
        panic!("{h:?}");
    };
    assert_eq!(contact, Contact::Crossing);
    assert!((t - 5.0).abs() <= 1e-12, "{t}");
    // The net's `u` at the quarter turn (`theta = u` only at the stations).
    let Surface::Procedural(q) = &s else { panic!() };
    let Definition::Sweep(w) = q.definition() else {
        panic!()
    };
    let Motion::Screw(m) = w.motion() else {
        panic!()
    };
    assert!(
        (uv.x - m.param_at(0.5 * PI)).abs() <= 1e-12 && (uv.y - 1.5).abs() <= 1e-12,
        "{uv:?}"
    );
    assert!(
        point.distance(Point3::new(0.0, 1.5, 1.5)) <= 1e-12,
        "{point:?}"
    );
    let c = Curve::Line(Line::new(Point3::new(-5.0, 3.0, 1.5), Vec3::X).unwrap());
    assert!(hits(&c, &ce, &s, &se).is_empty());
}

#[test]
fn a_box_s_top_edge_touches_its_upright_edge_s_wall_at_the_corner_only() {
    // The box of the touch test: the wall of the upright edge x = 2, y = 0 lies on the
    // cylinder of radius 2 and ends at the corner (2, 0, 1); the top edge x = 2, z = 1 is
    // tangent to that cylinder there and meets the wall nowhere else.
    let (s, se) = wall(Point3::new(2.0, 0.0, 0.0), Vec3::Z, unit(), 2.0, unit());
    let c = Curve::Line(Line::new(Point3::new(2.0, 0.0, 1.0), Vec3::Y).unwrap());
    assert!(crate::reads_exactly_along(&c, &unit(), &s));
    assert_eq!(
        hits(&c, &unit(), &s, &se),
        vec![CurveSurfaceHit::Point {
            t: 0.0,
            uv: Point2::new(0.0, 1.0),
            point: Point3::new(2.0, 0.0, 1.0),
            contact: Contact::Tangent,
        }]
    );
}

#[test]
fn a_line_through_the_cylinder_crosses_the_wall_where_its_height_is_on_it() {
    // The upright generator x = 2, z in 0..1, one turn at pitch 6: half a turn on the wall is
    // at x = -2 between heights 3 and 4. The line y = 0, z = 3.5 crosses the cylinder at
    // x = -2 (on the wall, v = 0.5) and x = 2 (the wall is at heights 0..1 and 6..7 there).
    let turn = Extent1d::new(0.0, 2.0 * PI).unwrap();
    let (s, se) = wall(Point3::new(2.0, 0.0, 0.0), Vec3::Z, unit(), 6.0, turn);
    let c = Curve::Line(Line::new(Point3::new(-5.0, 0.0, 3.5), Vec3::X).unwrap());
    let ce = Extent1d::new(0.0, 10.0).unwrap();
    let h = hits(&c, &ce, &s, &se);
    let [
        CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact,
        },
    ] = h[..]
    else {
        panic!("{h:?}");
    };
    assert_eq!(contact, Contact::Crossing);
    assert!((t - 3.0).abs() <= 1e-12, "{t}");
    assert!(
        (uv.x - PI).abs() <= 1e-12 && (uv.y - 0.5).abs() <= 1e-12,
        "{uv:?}"
    );
    assert!(
        point.distance(Point3::new(-2.0, 0.0, 3.5)) <= 1e-12,
        "{point:?}"
    );
    // Outside the cylinder by more than the tolerance: no hit.
    let c = Curve::Line(Line::new(Point3::new(-5.0, 2.001, 3.5), Vec3::X).unwrap());
    assert!(hits(&c, &ce, &s, &se).is_empty());
}

#[test]
fn a_level_line_s_hit_between_stations_has_the_net_s_u() {
    // BB2's fine thread: the wall of the box's bottom radial edge (z = -0.7, from (8, -12) to
    // (8, -4.5)) under the pitch-1 screw over three turns stands at z = 0.2 on the ruling turned
    // by 0.9 turns, between two of the net's stations; the box's top outer edge (y = -12,
    // z = 0.2) crosses it where that ruling meets y = -12,
    // (1.1700334839339854, -12, 0.2). The face's `u` there is the net's, whose angle is
    // `turn_at(u)`: the surface at the hit's `uv` is the hit point (read at `u = theta` it was
    // 9e-5 off).
    let turn = Extent1d::new(0.0, 6.0 * PI).unwrap();
    let (s, se) = wall(
        Point3::new(8.0, -12.0, -0.7),
        Vec3::new(0.0, 7.5, 0.0),
        unit(),
        1.0,
        turn,
    );
    let theta = 0.9 * 2.0 * PI;
    let (sn, cs) = fmath::sin_cos(theta);
    let y = (-12.0 - 8.0 * sn) / cs;
    let truth = Point3::new(8.0 * cs - y * sn, -12.0, 0.2);
    let c = Curve::Line(Line::new(Point3::new(-8.0, -12.0, 0.2), Vec3::X * 16.0).unwrap());
    let h = hits(&c, &unit(), &s, &se);
    let [CurveSurfaceHit::Point { uv, point, .. }] = h[..] else {
        panic!("{h:?}");
    };
    assert!(point.distance(truth) <= 1e-12, "{point:?} {truth:?}");
    let Surface::Procedural(q) = &s else { panic!() };
    let Definition::Sweep(w) = q.definition() else {
        panic!()
    };
    let Motion::Screw(m) = w.motion() else {
        panic!()
    };
    assert!(m.stations().iter().all(|&t| (t - theta).abs() > 1e-3));
    assert!((uv.x - m.param_at(theta)).abs() <= 1e-12, "{uv:?}");
    let on = s.point(uv);
    assert!(on.distance(truth) <= 1e-9, "{on:?} {truth:?}");
}
