// Written for solidcorex. Apache-2.0.
// A port of solidcore `solidcore/crates/solidcore-kernel/src/surface/cylinder_circle.rs`
// (its tests module) at pin 303f928276.
//! The delete-face cylinder helpers: circles and rulings of a cylinder, the line two planes
//! share, and the arc between two points of a circle on the side asked.
#![allow(clippy::expect_used)]

use core::f64::consts::PI;

use scx_algo::geom::cylinder_circle::{
    Cylinder, arc_toward, circle_arc_through, plane_pair_line, three_planes_meet,
};
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    UnitVec3::checked(v(x, y, z)).expect("unit")
}

fn cylinder() -> Cylinder {
    Cylinder {
        origin: p(0.0, 0.0, 0.0),
        axis: unit(0.0, 0.0, 1.0),
        radius: 2.0,
    }
}

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

#[test]
fn a_circle_about_the_axis_at_its_height_is_on_the_cylinder() {
    let frame = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    assert!(cylinder().is_circle_at(p(0.0, 0.0, 5.0), frame, 2.0, 5.0, 1e-9));
}

#[test]
fn a_tilted_or_off_axis_or_other_radius_circle_is_not() {
    let c = cylinder();
    let frame = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    let at = p(0.0, 0.0, 5.0);
    let s = 1.0 / f64::sqrt(2.0);
    // Its normal x × y is (s, 0, s): tilted 45 degrees.
    let tilted = (v(0.0, 1.0, 0.0), v(-s, 0.0, s));
    assert!(!c.is_circle_at(at, tilted, 2.0, 5.0, 1e-9), "tilted");
    assert!(
        !c.is_circle_at(p(0.5, 0.0, 5.0), frame, 2.0, 5.0, 1e-9),
        "off the axis"
    );
    assert!(!c.is_circle_at(at, frame, 3.0, 5.0, 1e-9), "other radius");
    assert!(!c.is_circle_at(at, frame, 2.0, 6.0, 1e-9), "other height");
}

#[test]
fn the_frame_at_a_point_starts_on_its_radial_side() {
    let c = cylinder();
    let q = p(0.0, 2.0, 5.0);
    let (x, y) = c.frame_at(q).expect("off the axis");
    assert!(x.dot(*c.axis).abs() < 1e-12, "x square to the axis");
    assert!(
        (y.as_vec() - c.axis.cross(*x)).length() < 1e-12,
        "y is axis × x"
    );
    assert!((q - c.centre_at(q)).dot(*x) > 0.0, "q on the +x side");
    assert!(
        (x.as_vec() - v(0.0, 1.0, 0.0)).length() < 1e-12,
        "x points at q"
    );
    // Not in the pin (it divides by zero): a point on the axis has no frame.
    assert_eq!(c.frame_at(p(0.0, 0.0, 3.0)), None);
}

#[test]
fn points_at_one_height_share_a_circle() {
    let c = cylinder();
    assert!(c.same_circle(p(1.0, 0.0, 3.0), p(0.0, 2.0, 3.0), 1e-9));
    assert!(!c.same_circle(p(0.0, 0.0, 3.0), p(0.0, 0.0, 3.5), 0.1));
}

#[test]
fn a_short_arc_on_a_large_circle_is_not_a_full_turn() {
    let r = 1.0e5;
    let (a, b) = (
        p(r, 0.0, 0.0),
        p(r * fmath::cos(0.02), r * fmath::sin(0.02), 0.0),
    );
    let arc = arc_toward(a, b, ORIGIN, unit(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), 0.024).expect("arc");
    assert!((arc.sweep - 0.02).abs() < 1e-12, "{}", arc.sweep);
}

#[test]
fn a_short_arc_through_its_midpoint_is_an_arc() {
    let at = |deg: f64| {
        let t = deg.to_radians();
        p(10.0 * fmath::cos(t), 10.0 * fmath::sin(t), 0.0)
    };
    let arc = circle_arc_through(
        (at(0.0), at(2.0)),
        at(1.0),
        ORIGIN,
        unit(0.0, 0.0, 1.0),
        1e-3,
    )
    .expect("arc");
    assert!(
        (arc.sweep - 2f64.to_radians()).abs() < 1e-9,
        "{}",
        arc.sweep
    );
}

#[test]
fn a_half_circle_through_its_top_point_goes_the_top_way() {
    let arc = circle_arc_through(
        (p(2.0, 0.0, 0.0), p(-2.0, 0.0, 0.0)),
        p(0.0, 2.0, 0.0),
        ORIGIN,
        unit(0.0, 0.0, 1.0),
        1e-9,
    )
    .expect("arc");
    assert!((arc.sweep - PI).abs() < 1e-12, "{}", arc.sweep);
    let mid = arc.at(ORIGIN, 0.5);
    assert!(mid.distance(p(0.0, 2.0, 0.0)) < 1e-9, "{mid:?}");
}

#[test]
fn the_arc_goes_round_on_the_side_asked() {
    let (a, b) = (p(0.0, 10.0, 0.0), p(0.0, -10.0, 0.0));
    let z = unit(0.0, 0.0, 1.0);
    for (out, mid_x) in [(1.0, 10.0), (-1.0, -10.0)] {
        let arc = arc_toward(a, b, ORIGIN, z, v(out, 0.0, 0.0), 1e-9).expect("arc");
        let mid = arc.at(ORIGIN, 0.5);
        assert!((mid.x - mid_x).abs() < 1e-9, "{mid:?}");
    }
    assert!(arc_toward(a, a, ORIGIN, z, v(0.0, 0.0, 0.0), 1e-9).is_none());
}

#[test]
fn a_plane_square_to_the_axis_cuts_the_circle_its_points_lie_on() {
    let c = Cylinder {
        radius: 10.0,
        ..cylinder()
    };
    let z = v(0.0, 0.0, 1.0);
    let ends = (p(10.0, 0.0, 4.0), p(0.0, 10.0, 4.0));
    assert_eq!(c.plane_circle(z, 4.0, ends, 1e-9), Some(p(0.0, 0.0, 4.0)));
    assert_eq!(c.plane_circle(z, 5.0, ends, 1e-9), None);
    assert_eq!(c.plane_circle(v(1.0, 0.0, 0.0), 4.0, ends, 1e-9), None);
    assert!(c.on_circle(ends.0, 4.0, 1e-9) && !c.on_circle(ends.0, 3.0, 1e-9));
    assert!(
        c.is_ruling(ORIGIN, p(0.0, 0.0, -3.0), 1e-9)
            && !c.is_ruling(ORIGIN, p(1.0, 0.0, 1.0), 1e-9)
    );
}

#[test]
fn a_ruling_tilted_just_inside_tol_is_one_and_just_outside_is_not() {
    let c = cylinder();
    let start = p(2.0, 0.0, 0.0);
    let tol = 0.01;
    let end = |dx: f64| start + v(dx, 0.0, 10.0);
    assert!(c.is_ruling(start, end(0.009), tol), "inside tol");
    assert!(!c.is_ruling(start, end(0.011), tol), "outside tol");
}

#[test]
fn a_circle_tilted_just_inside_tol_is_one_and_just_outside_is_not() {
    let c = cylinder();
    let at = p(0.0, 0.0, 5.0);
    let x = v(1.0, 0.0, 0.0);
    let tilted = |s: f64| v(0.0, f64::sqrt(1.0 - s * s), s);
    let tol = 0.02;
    assert!(
        c.is_circle_at(at, (x, tilted(0.009)), 2.0, 5.0, tol),
        "inside tol"
    );
    assert!(
        !c.is_circle_at(at, (x, tilted(0.011)), 2.0, 5.0, tol),
        "outside tol"
    );
}

#[test]
fn two_planes_meet_in_a_line_on_both_planes() {
    let (p0, u) = plane_pair_line(unit(1.0, 0.0, 0.0), 2.0, unit(0.0, 1.0, 0.0), 3.0, 1e-9)
        .expect("the planes meet");
    assert!(p0.distance(p(2.0, 3.0, 0.0)) < 1e-12, "p0 on both planes");
    assert!(
        (u.as_vec() - v(0.0, 0.0, 1.0)).length() < 1e-12,
        "u along the line"
    );
    assert!(
        plane_pair_line(unit(1.0, 0.0, 0.0), 2.0, unit(1.0, 0.0, 0.0), 3.0, 1e-9).is_none(),
        "parallel planes"
    );
}

#[test]
fn a_line_meets_the_cylinder_at_its_two_roots_or_misses() {
    let c = cylinder();
    let x = unit(1.0, 0.0, 0.0);
    let hits = c.line_hits(p(0.0, 0.0, 7.0), x, 1e-9);
    assert_eq!(hits.len(), 2);
    let near = |i: usize, q: Point3| hits.get(i).is_some_and(|h| h.distance(q) < 1e-12);
    assert!(
        near(0, p(-2.0, 0.0, 7.0)) && near(1, p(2.0, 0.0, 7.0)),
        "{hits:?}"
    );
    assert!(c.line_hits(p(0.0, 5.0, 7.0), x, 1e-9).is_empty());
}

#[test]
fn planes_are_parallel_by_the_sine_between_them_at_any_size() {
    let tilted = |s: f64| unit(s, 0.0, f64::sqrt(1.0 - s * s));
    let z = unit(0.0, 0.0, 1.0);
    for d in [1.0e-3, 2.0e5] {
        assert!(plane_pair_line(z, d, tilted(0.1), d, 1e-6).is_some(), "{d}");
        assert!(
            plane_pair_line(z, d, tilted(1e-7), d, 1e-6).is_none(),
            "{d}"
        );
    }
}

#[test]
fn a_line_runs_along_the_cylinder_by_its_drift_over_one_radius() {
    let leaning = |s: f64| unit(s, 0.0, f64::sqrt(1.0 - s * s));
    for r in [5.0e-4, 1.0e5] {
        let c = Cylinder {
            radius: r,
            ..cylinder()
        };
        // A length tolerance of 1e-6 of the diameter.
        let tol = 2.0 * r * 1e-6;
        assert_eq!(c.line_hits(ORIGIN, leaning(0.1), tol).len(), 2, "{r}");
        assert!(c.line_hits(ORIGIN, leaning(1e-6), tol).is_empty(), "{r}");
    }
}

#[test]
fn a_cylinder_with_the_same_axis_and_radius_is_the_same_one() {
    let c = cylinder();
    let shifted = Cylinder {
        origin: p(0.0, 0.0, 9.0),
        ..c
    };
    assert!(c.same_cylinder(&shifted, 1e-9), "a point of the same axis");
    let off = Cylinder {
        origin: p(0.5, 0.0, 0.0),
        ..c
    };
    assert!(!c.same_cylinder(&off, 1e-9), "another axis");
    let wider = Cylinder { radius: 3.0, ..c };
    assert!(!c.same_cylinder(&wider, 1e-9), "another radius");
}

#[test]
fn a_point_on_the_wall_is_within_tol_of_it() {
    let c = cylinder();
    assert!(c.on_wall(p(2.0, 0.0, 5.0), 1e-9));
    assert!(!c.on_wall(p(1.0, 0.0, 5.0), 1e-9));
}

#[test]
fn a_line_runs_along_the_axis_only_within_tol() {
    // The pin's `runs_along_axis` is `is_ruling`.
    let c = cylinder();
    let up = p(0.1, 0.0, 3.0);
    assert!(c.is_ruling(ORIGIN, p(0.0, 0.0, 3.0), 1e-6));
    assert!(!c.is_ruling(ORIGIN, up, 1e-6), "leans off the axis");
    assert!(c.is_ruling(ORIGIN, up, 0.2), "within a looser tol");
}

#[test]
fn a_round_edge_arcs_about_the_axis_on_the_middle_samples_side() {
    let c = cylinder();
    let at = |deg: f64, z: f64| {
        let t = deg.to_radians();
        p(2.0 * fmath::cos(t), 2.0 * fmath::sin(t), z)
    };
    let pts: Vec<Point3> = (0..=4).map(|i| at(f64::from(i) * 22.5, 5.0)).collect();
    let (centre, out) = c
        .round_side(&pts, at(0.0, 5.0), at(90.0, 5.0), 1e-9)
        .expect("round");
    assert!(
        centre.distance(p(0.0, 0.0, 5.0)) < 1e-12,
        "centre on the axis"
    );
    assert!(
        out.dot(v(1.0, 1.0, 0.0)) > 0.0,
        "the middle's side of the chord"
    );
    assert!(
        c.round_side(&pts, at(0.0, 5.0), at(90.0, 6.0), 1e-9)
            .is_none(),
        "b off the height"
    );
}

#[test]
fn three_planes_meet_at_a_box_corner_and_not_along_a_ridge() {
    let (x, y, z) = (
        unit(1.0, 0.0, 0.0),
        unit(0.0, 1.0, 0.0),
        unit(0.0, 0.0, 1.0),
    );
    assert_eq!(
        three_planes_meet([(x, 2.0), (y, 3.0), (z, 4.0)]),
        Some(p(2.0, 3.0, 4.0))
    );
    // Three planes through the z axis share it: no corner.
    let s = f64::sqrt(0.5);
    assert_eq!(
        three_planes_meet([(x, 0.0), (y, 0.0), (unit(s, s, 0.0), 0.0)]),
        None
    );
}
