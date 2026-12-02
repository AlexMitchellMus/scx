// Written for solidcorex. Apache-2.0.
//! Truth tests: each solve's result checked against the closed form it must satisfy.

use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Axis, Point3, Vec3};

use super::{
    CurveShape, Operand, WireConstraint, WireCurve, WireKind, WirePlane, WireSolved, WireSystem,
    arc_through, solve_wires,
};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn near(a: Point3, b: Point3, tol: f64) -> bool {
    (a.x - b.x).abs() <= tol && (a.y - b.y).abs() <= tol && (a.z - b.z).abs() <= tol
}

fn line(sys: &mut WireSystem, a: Point3, b: Point3) -> (usize, usize) {
    let first = sys.points.len();
    sys.points.extend([a, b]);
    sys.curves.push(WireCurve {
        first,
        len: 2,
        shape: CurveShape::Through,
    });
    (first, first + 1)
}

fn arc(sys: &mut WireSystem, a: Point3, b: Point3, c: Point3) -> [usize; 3] {
    let first = sys.points.len();
    sys.points.extend([a, b, c]);
    sys.curves.push(WireCurve {
        first,
        len: 3,
        shape: CurveShape::Arc,
    });
    [first, first + 1, first + 2]
}

fn con(sys: &mut WireSystem, kind: WireKind, pts: &[usize]) -> usize {
    sys.constraints.push(WireConstraint {
        kind,
        operands: Some(pts.iter().map(|s| Operand::Moving(*s)).collect()),
    });
    sys.constraints.len() - 1
}

fn fix(sys: &mut WireSystem, s: usize) {
    let at = sys.points[s];
    con(sys, WireKind::Fix { at }, &[s]);
}

fn solve(sys: &WireSystem, hold: Option<usize>) -> WireSolved {
    let mut budget = Budget::new(super::WIRE_WORK);
    solve_wires(sys, hold, true, &mut budget, &Stop::default()).expect("not stopped")
}

fn len(a: Point3, b: Point3) -> f64 {
    let (dx, dy, dz) = (a.x - b.x, a.y - b.y, a.z - b.z);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[test]
fn free_points_keep_every_freedom() {
    let mut sys = WireSystem::default();
    line(&mut sys, p(0.0, 0.0, 0.0), p(1.0, 2.0, 3.0));
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 6);
    assert_eq!(s.points, sys.points);
}

#[test]
fn a_length_dimension_moves_the_free_end_along_the_line() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(3.0, 4.0, 0.0));
    fix(&mut sys, a);
    con(&mut sys, WireKind::Distance { value: 10.0 }, &[a, b]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    assert_eq!(s.report.dof, 2);
    assert!(
        near(s.points[b], p(6.0, 8.0, 0.0), 1e-6),
        "{:?}",
        s.points[b]
    );
}

#[test]
fn a_point_on_a_line_drops_square_onto_it() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    sys.points.push(p(4.0, 3.0, 0.0));
    let q = sys.points.len() - 1;
    con(&mut sys, WireKind::PointOnLine, &[q, a, b]);
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 1);
    assert!(
        near(s.points[q], p(4.0, 0.0, 0.0), 1e-6),
        "{:?}",
        s.points[q]
    );
}

#[test]
fn along_an_axis_the_ends_share_the_other_two_coordinates() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(100.0, 3.0, -2.0));
    con(&mut sys, WireKind::AlongAxis { axis: Axis::X }, &[a, b]);
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 4);
    let (pa, pb) = (s.points[a], s.points[b]);
    assert!((pa.y - pb.y).abs() < 1e-6 && (pa.z - pb.z).abs() < 1e-6);
    assert!((pb.x - pa.x - 100.0).abs() < 1e-3);
}

#[test]
fn conflicting_fixes_fail_and_move_nothing() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    let axis = con(
        &mut sys,
        WireKind::AxisDistance {
            axis: Axis::X,
            reversed: false,
            value: 5.0,
        },
        &[a, b],
    );
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(s.report.failing, vec![axis]);
    assert_eq!(s.points, sys.points);
}

#[test]
fn a_held_point_stays_where_it_is_put() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(3.0, 4.0, 0.0));
    fix(&mut sys, a);
    con(&mut sys, WireKind::Distance { value: 5.0 }, &[a, b]);
    // Dragged to a place the length allows.
    sys.points[b] = p(0.0, 0.0, 5.0);
    let s = solve(&sys, Some(b));
    assert!(s.report.ok);
    assert!(near(s.points[b], p(0.0, 0.0, 5.0), 1e-9));
}

#[test]
fn a_radius_dimension_sets_the_circumradius() {
    let mut sys = WireSystem::default();
    let [s0, t, e] = arc(
        &mut sys,
        p(-5.0, 0.0, 0.0),
        p(0.0, 5.0, 0.0),
        p(5.0, 0.0, 0.0),
    );
    fix(&mut sys, s0);
    fix(&mut sys, e);
    con(&mut sys, WireKind::Radius { value: 8.0 }, &[s0, t, e]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    let (_, r) = arc_through(s.points[s0], s.points[t], s.points[e]).expect("an arc");
    assert!((r - 8.0).abs() < 1e-6, "{r}");
}

#[test]
fn an_arc_squeezed_into_a_line_fails() {
    let mut sys = WireSystem::default();
    let [s0, t, e] = arc(
        &mut sys,
        p(-5.0, 0.0, 0.0),
        p(0.0, 5.0, 0.0),
        p(5.0, 0.0, 0.0),
    );
    fix(&mut sys, s0);
    fix(&mut sys, e);
    let on = con(&mut sys, WireKind::PointOnLine, &[t, s0, e]);
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(s.report.failing, vec![on]);
    assert_eq!(s.points, sys.points);
}

#[test]
fn an_angle_turns_a_line() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(0.0, 0.0, 0.0), p(8.0, 6.0, 0.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    con(&mut sys, WireKind::Coincident, &[a, c]);
    let third = core::f64::consts::FRAC_PI_3;
    con(
        &mut sys,
        WireKind::Angle {
            a_reversed: false,
            b_reversed: false,
            value: third,
        },
        &[a, b, c, d],
    );
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    let (u, v) = (s.points[b] - s.points[a], s.points[d] - s.points[c]);
    let cos = u.dot(v) / (len(s.points[a], s.points[b]) * len(s.points[c], s.points[d]));
    assert!((cos - 0.5).abs() < 1e-6, "{cos}");
}

#[test]
fn perpendicular_lines_that_start_parallel_are_nudged_square() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(0.0, 5.0, 0.0), p(10.0, 5.0, 0.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    fix(&mut sys, c);
    con(&mut sys, WireKind::Perpendicular, &[a, b, c, d]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    let (u, v) = (s.points[b] - s.points[a], s.points[d] - s.points[c]);
    assert!(u.dot(v).abs() < 1e-5, "{:?}", s.points[d]);
}

#[test]
fn a_point_on_a_plane_and_its_distance_from_another() {
    let mut sys = WireSystem::default();
    sys.points.push(p(1.0, 2.0, 3.0));
    let n = Vec3::new(1.0, 0.0, 1.0) * (0.5f64).sqrt();
    let plane = WirePlane {
        origin: p(0.0, 0.0, 5.0),
        normal: n,
    };
    con(&mut sys, WireKind::OnPlane { plane }, &[0]);
    con(
        &mut sys,
        WireKind::PlaneDistance {
            plane: WirePlane::origin_square_to(Axis::Y),
            reversed: false,
            value: 4.0,
        },
        &[0],
    );
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 1);
    let q = s.points[0];
    assert!(
        (q.x + q.z - 5.0).abs() < 1e-6 && (q.y - 4.0).abs() < 1e-6,
        "{q:?}"
    );
}

#[test]
fn equal_lines_and_parallel_lines() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(10.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(0.0, 5.0, 0.0), p(4.0, 7.0, 1.0));
    fix(&mut sys, a);
    fix(&mut sys, b);
    fix(&mut sys, c);
    con(&mut sys, WireKind::Parallel, &[a, b, c, d]);
    con(&mut sys, WireKind::Equal { arcs: false }, &[a, b, c, d]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    assert_eq!(s.report.dof, 0);
    assert!(
        near(s.points[d], p(10.0, 5.0, 0.0), 1e-6),
        "{:?}",
        s.points[d]
    );
}

#[test]
fn operands_the_caller_could_not_place_fail() {
    let mut sys = WireSystem::default();
    line(&mut sys, p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    sys.constraints.push(WireConstraint {
        kind: WireKind::Coincident,
        operands: None,
    });
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(s.report.failing, vec![0]);
}

#[test]
fn a_point_held_to_fixed_geometry() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(1.0, 1.0, 1.0), p(10.0, 0.0, 0.0));
    sys.constraints.push(WireConstraint {
        kind: WireKind::Coincident,
        operands: Some(vec![Operand::Moving(a), Operand::Fixed(p(50.0, 0.0, 0.0))]),
    });
    con(&mut sys, WireKind::Distance { value: 10.0 }, &[a, b]);
    let s = solve(&sys, None);
    assert!(s.report.ok);
    assert_eq!(s.report.dof, 2);
    assert!(near(s.points[a], p(50.0, 0.0, 0.0), 0.0));
    assert!((len(s.points[a], s.points[b]) - 10.0).abs() < 1e-6);
}

#[test]
fn the_arc_through_three_points() {
    let (c, r) = arc_through(p(1.0, 0.0, 2.0), p(0.0, 1.0, 2.0), p(-1.0, 0.0, 2.0)).expect("arc");
    assert!(near(c, p(0.0, 0.0, 2.0), 1e-12) && (r - 1.0).abs() < 1e-12);
    assert!(arc_through(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(2.0, 0.0, 0.0)).is_none());
}

#[test]
fn measures() {
    let at = [p(0.0, 0.0, 0.0), p(3.0, 4.0, 0.0)];
    assert_eq!(WireKind::Distance { value: 0.0 }.measure(&at), Some(5.0));
    let tri = [p(-5.0, 0.0, 0.0), p(0.0, 5.0, 0.0), p(5.0, 0.0, 0.0)];
    let r = WireKind::Radius { value: 0.0 }
        .measure(&tri)
        .expect("radius");
    assert!((r - 5.0).abs() < 1e-12);
    let rise = WireKind::PlaneAngle {
        plane: WirePlane::origin_square_to(Axis::Z),
        reversed: false,
        value: 0.0,
    }
    .measure(&[p(0.0, 0.0, 0.0), p(3.0_f64.sqrt(), 0.0, 1.0)])
    .expect("angle");
    assert!((rise - core::f64::consts::FRAC_PI_6).abs() < 1e-12);
}
