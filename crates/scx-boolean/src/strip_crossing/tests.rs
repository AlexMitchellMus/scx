// Written for solidcorex. Apache-2.0.
//! The pin's `coincident_strip` unit tests for the band test, the slack and the sides of an
//! edge end, in scx's terms: the reach for the pin's tolerance, hull points from
//! `Curve::hull_points`.

use std::sync::Arc;

use scx_curve::Curve;
use scx_curve::Line;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::{Plane, beside, slack, within_band};

const REACH: f64 = 1e-5;
const LEN: f64 = 10.0;
const OFF: f64 = 5e-6;

fn cubic(points: [Point3; 4]) -> Curve {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

/// The plane y = 0.
fn y0() -> Plane {
    Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 1.0, 0.0),
    }
}

/// Whether `curve` over `[0, 1]` lies within the band of y = 0 on its side above (`.0`) and
/// below (`.1`), by its hull points (no slack beyond their rounding).
fn sides_of(curve: &Curve) -> Option<(bool, bool)> {
    let (hull, e) = curve.hull_points(0.0, 1.0)?;
    let e = 3.0_f64.sqrt() * e;
    let side = |sense: f64| hull.iter().all(|&q| within_band(q, e, y0(), sense, REACH));
    Some((side(1.0), side(-1.0)))
}

/// The pin's `a_bowed_boundary_is_no_bound` (tangency-labs/solidcraft#16146): a boundary
/// whose start, middle and end lie in the band but which bows far off it in between is no
/// bound.
#[test]
fn a_bowed_boundary_is_no_bound() {
    let h = 100.0 * REACH;
    let curve = cubic([
        Point3::new(0.0, OFF, 0.0),
        Point3::new(LEN / 3.0, OFF + h, 0.0),
        Point3::new(2.0 * LEN / 3.0, OFF - h, 0.0),
        Point3::new(LEN, OFF, 0.0),
    ]);
    for t in [0.0, 0.5, 1.0] {
        assert!(curve.point(t).y.abs() < REACH, "sample {t} is in the band");
    }
    let t = (3.0 - 3.0_f64.sqrt()) / 6.0;
    assert!(curve.point(t).y - OFF > 25.0 * REACH);
    assert_eq!(sides_of(&curve), Some((false, false)));
}

/// The pin's `a_straight_spline_or_line_bounds_the_strip`: a B-spline whose control points
/// lie on one line in the band, and a line segment, bound the strip.
#[test]
fn a_straight_spline_or_line_bounds_the_strip() {
    let straight = cubic([
        Point3::new(0.0, OFF, 0.0),
        Point3::new(LEN / 4.0, OFF, 0.0),
        Point3::new(LEN / 2.0, OFF, 0.0),
        Point3::new(LEN, OFF, 0.0),
    ]);
    let line =
        Curve::Line(Line::new(Point3::new(0.0, OFF, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    assert_eq!(sides_of(&straight), Some((true, true)));
    // The line over [0, LEN].
    let (hull, e) = line.hull_points(0.0, LEN).unwrap();
    assert!(
        hull.iter()
            .all(|&q| within_band(q, e, y0(), 1.0, REACH) && within_band(q, e, y0(), -1.0, REACH))
    );
}

/// The pin's `a_nan_hull_point_is_no_bound`: a NaN coordinate or slack never lies in the band.
#[test]
fn a_nan_hull_point_is_no_bound() {
    let good = Point3::new(0.0, OFF, 0.0);
    for sense in [1.0, -1.0] {
        assert!(within_band(good, 0.0, y0(), sense, REACH));
        assert!(!within_band(
            Point3::new(1.0, f64::NAN, 0.0),
            0.0,
            y0(),
            sense,
            REACH
        ));
        assert!(!within_band(good, f64::NAN, y0(), sense, REACH));
    }
}

/// The face on z = `off`.
fn own(off: f64) -> Plane {
    Plane {
        origin: Point3::new(0.0, 0.0, off),
        normal: Vec3::new(0.0, 0.0, 1.0),
    }
}

/// The pin's `an_edge_end_within_its_tolerance_of_the_other_plane_is_on_neither_side`: an
/// edge end on the other plane within its edge's accuracy counts on neither side; past it
/// (times the sine) and its offset from the face's own plane, on its side.
#[test]
fn an_edge_end_within_its_accuracy_of_the_other_plane_is_on_neither_side() {
    let q = |y: f64| Point3::new(1.0, y, 0.0);
    let (sine, zone) = (1.0, 1e-7);
    assert_eq!(beside(own(0.0), y0(), sine, zone, q(5e-8)), (false, false));
    assert_eq!(beside(own(0.0), y0(), sine, zone, q(-5e-8)), (false, false));
    assert_eq!(beside(own(0.0), y0(), sine, zone, q(2e-7)), (true, false));
    assert_eq!(beside(own(0.0), y0(), sine, zone, q(-2e-7)), (false, true));
    // The end 2e-7 off the face's own plane: its 2e-7 above no longer counts.
    assert_eq!(beside(own(2e-7), y0(), sine, zone, q(2e-7)), (false, false));
    assert_eq!(
        beside(own(0.0), y0(), sine, f64::NAN, q(1.0)),
        (false, false)
    );
}

/// The pin's `an_edge_off_its_plane_or_with_a_grown_tolerance_widens_the_bound`: a point
/// 5e-6 from the other plane is in the band of 1e-5 for an edge on its face's plane at the
/// accuracy 1e-5, not when the edge sits 1.5e-5 off its face's plane, nor at the accuracy
/// 1e-4 across a crossing of sine 0.1.
#[test]
fn an_edge_off_its_plane_or_with_a_grown_accuracy_widens_the_bound() {
    let q = Point3::new(1.0, 5e-6, 0.0);
    let sine = 0.1;
    let inside =
        |off: f64, zone: f64| within_band(q, slack(own(off), sine, zone, q, 0.0), y0(), 1.0, REACH);
    assert!(inside(0.0, 1e-5));
    assert!(!inside(1.5e-5, 1e-5));
    assert!(!inside(0.0, 1e-4));
    assert!(slack(own(0.0), sine, f64::NAN, q, 0.0).is_nan());
}
