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

/// A sketch of points alone.
fn dots(points: &[Point3]) -> WireSystem {
    WireSystem {
        points: points.to_vec(),
        ..WireSystem::default()
    }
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

/// An arc of radius 5 whose top a [`WireKind::Fix`] pulls down onto the line between its ends,
/// where no circle runs through its three points: its slots and the constraint's id.
fn flattened(sys: &mut WireSystem, y: f64) -> ([usize; 3], usize) {
    let slots = arc(sys, p(-5.0, y, 0.0), p(0.0, y + 5.0, 0.0), p(5.0, y, 0.0));
    let at = p(0.0, y, 0.0);
    (slots, con(sys, WireKind::Fix { at }, &[slots[1]]))
}

/// The constraints that failed, in id order.
fn failing(s: &WireSolved) -> Vec<usize> {
    let mut ids = s.report.failing.clone();
    ids.sort_unstable();
    ids
}

/// Each curve that can't be built again puts back its own points and names what moved them.
/// However many do, with however few solved groups beside them, the rest is placed.
#[test]
fn a_fix_that_flattens_an_arc_holds_back_that_arc_alone() {
    for arcs in 0..4 {
        for groups in 0..3 {
            let mut sys = WireSystem::default();
            let (_, moved) = line(&mut sys, p(0.0, 0.0, 9.0), p(1.0, 0.0, 9.0));
            con(
                &mut sys,
                WireKind::Fix {
                    at: p(7.0, 0.0, 9.0),
                },
                &[moved],
            );
            let sized: Vec<_> = (0..groups)
                .map(|g| {
                    let y = f64::from(g);
                    let (a, b) = line(&mut sys, p(0.0, y, 5.0), p(1.0, y, 5.0));
                    fix(&mut sys, a);
                    con(&mut sys, WireKind::Distance { value: 3.0 }, &[a, b]);
                    (a, b)
                })
                .collect();
            let (flat, want): (Vec<_>, Vec<_>) = (0..arcs)
                .map(|k| flattened(&mut sys, 20.0 * f64::from(k)))
                .unzip();
            let s = solve(&sys, None);
            let case = format!("{arcs} arcs, {groups} groups: {:?}", s.report);
            assert_eq!(s.report.ok, arcs == 0, "{case}");
            assert_eq!(failing(&s), want, "{case}");
            assert_eq!(s.points[moved], p(7.0, 0.0, 9.0), "{case}");
            for (a, b) in sized {
                assert!((len(s.points[a], s.points[b]) - 3.0).abs() < 1e-6, "{case}");
            }
            for i in flat.into_iter().flatten() {
                assert_eq!(s.points[i], sys.points[i], "{case}");
            }
        }
    }
}

/// A line whose two ends are joined to one point has no length: the joins are named.
#[test]
fn joins_that_close_a_line_up_are_named() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(0.0, 3.0, 0.0), p(4.0, 3.0, 0.0));
    let joins = [
        con(&mut sys, WireKind::Coincident, &[a, c]),
        con(&mut sys, WireKind::Coincident, &[b, c]),
    ];
    con(
        &mut sys,
        WireKind::Fix {
            at: p(9.0, 3.0, 0.0),
        },
        &[d],
    );
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(failing(&s), joins);
    assert_eq!(s.points[d], p(9.0, 3.0, 0.0));
    for i in [a, b, c] {
        assert_eq!(s.points[i], sys.points[i]);
    }
}

/// A group solved against a place its anchor then has to leave goes back with it, and so does
/// a constraint between fixed points.
#[test]
fn what_reads_a_rejected_anchor_fails_with_it() {
    let mut sys = WireSystem::default();
    let ([_, top, _], flat) = flattened(&mut sys, 0.0);
    let (_, free) = line(&mut sys, p(0.0, 0.0, 9.0), p(3.0, 0.0, 9.0));
    let reads = con(&mut sys, WireKind::Distance { value: 2.0 }, &[top, free]);
    // Holds of the places the two are fixed at, and not of the one the arc's top goes back to.
    let (_, other) = line(&mut sys, p(8.0, 0.0, 9.0), p(9.0, 0.0, 0.0));
    con(
        &mut sys,
        WireKind::Fix {
            at: p(6.0, 0.0, 0.0),
        },
        &[other],
    );
    let between = con(&mut sys, WireKind::Distance { value: 6.0 }, &[top, other]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![flat, reads, between]);
    assert_eq!(s.points, sys.points);
}

/// The ends of a flattened arc were fixed where they stood, or a rounding beside it: they are
/// not what broke the arc, so what is measured from one of them still solves.
#[test]
fn an_anchor_that_never_moved_still_holds() {
    for off in [0.0, 1e-12, 0.9 * super::ACCEPT] {
        let mut sys = WireSystem::default();
        let ([start, _, end], flat) = flattened(&mut sys, 0.0);
        fix(&mut sys, start);
        let at = sys.points[end] + Vec3::new(off, 0.0, 0.0);
        con(&mut sys, WireKind::Fix { at }, &[end]);
        let (_, free) = line(&mut sys, p(0.0, 0.0, 9.0), p(8.0, 0.0, 0.0));
        con(&mut sys, WireKind::Distance { value: 2.0 }, &[end, free]);
        let s = solve(&sys, None);
        assert_eq!(failing(&s), vec![flat], "off by {off}");
        assert_eq!(s.points[end], at, "off by {off}");
        assert!((len(s.points[end], s.points[free]) - 2.0).abs() < 1e-6);
    }
}

/// A join that is a rounding off has no part in it either, where a group moved the point it holds:
/// here the arc's top, onto the line between the ends.
#[test]
fn a_join_a_rounding_off_is_not_blamed_for_what_a_group_moved() {
    for off in [0.0, 1e-12, 0.9 * super::ACCEPT] {
        let mut sys = WireSystem::default();
        let (from, top, to) = (p(-5.0, 0.0, 0.0), p(0.0, 5.0, 0.0), p(5.0, 0.0, 0.0));
        let [a, b, c] = arc(&mut sys, from, top, to);
        let (d, _) = line(&mut sys, top + Vec3::new(off, 0.0, 0.0), p(0.0, 9.0, 0.0));
        con(&mut sys, WireKind::Coincident, &[b, d]);
        fix(&mut sys, a);
        fix(&mut sys, c);
        let flat = con(&mut sys, WireKind::PointOnLine, &[b, a, c]);
        let s = solve(&sys, None);
        assert_eq!(failing(&s), vec![flat], "off by {off}");
        assert_eq!(s.points, sys.points, "off by {off}");
    }
}

/// A line closed up by joins that are each within what a constraint may be off: no one of them
/// is off by more, so all are named.
#[test]
fn joins_that_break_a_curve_only_together_are_all_named() {
    let mut sys = WireSystem::default();
    let step = Vec3::new(0.9 * super::ACCEPT, 0.0, 0.0);
    let o = p(0.0, 0.0, 0.0);
    let (a, b) = line(&mut sys, o, o + step + step);
    sys.points.push(o + step);
    let joins = vec![
        con(&mut sys, WireKind::Coincident, &[a, 2]),
        con(&mut sys, WireKind::Coincident, &[2, b]),
    ];
    let s = solve(&sys, None);
    assert_eq!(failing(&s), joins);
    assert_eq!(s.points, sys.points);
}

/// Constraints between fixed points give one answer in every order they are listed.
#[test]
fn constraints_between_fixed_points_fail_alike_in_any_order() {
    // Three points fixed 1 mm on from where they are, 10 mm apart. The first distance holds,
    // the second doesn't.
    let kinds = [(10.0, [0, 1]), (12.0, [1, 2])];
    for order in [[0, 1], [1, 0]] {
        let mut sys = WireSystem::default();
        for i in 0..3 {
            let x = 10.0 * f64::from(i);
            sys.points.push(p(x, 0.0, 0.0));
        }
        for i in 0..3 {
            let at = sys.points[i] + Vec3::new(1.0, 0.0, 0.0);
            con(&mut sys, WireKind::Fix { at }, &[i]);
        }
        let mut ids = Vec::new();
        for k in order {
            let (value, ends) = kinds[k];
            ids.push(con(&mut sys, WireKind::Distance { value }, &ends));
        }
        let s = solve(&sys, None);
        assert!(!s.report.ok);
        assert_eq!(failing(&s), ids, "{order:?}");
        assert_eq!(s.points, sys.points, "{order:?}");
    }
}

/// A point that is no number ends the solve like any other curve that can't be built.
#[test]
fn a_curve_through_no_number_holds_back_itself_alone() {
    let mut sys = WireSystem::default();
    line(&mut sys, p(f64::NAN, 0.0, 0.0), p(1.0, 0.0, 0.0));
    let (_, b) = line(&mut sys, p(0.0, 5.0, 0.0), p(1.0, 5.0, 0.0));
    let at = p(6.0, 5.0, 0.0);
    con(&mut sys, WireKind::Fix { at }, &[b]);
    let s = solve(&sys, None);
    assert!(!s.report.ok);
    assert_eq!(s.points[b], at);
}

/// A group the work doesn't reach stays, with no constraint said to conflict; a fixed point
/// needs no solve.
#[test]
fn a_group_out_of_work_stays_where_it_was() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(1.0, 2.0, 3.0));
    fix(&mut sys, a);
    con(&mut sys, WireKind::Distance { value: 9.0 }, &[a, b]);
    let (_, d) = line(&mut sys, p(0.0, 5.0, 0.0), p(1.0, 5.0, 0.0));
    let at = p(6.0, 5.0, 0.0);
    con(&mut sys, WireKind::Fix { at }, &[d]);
    let s = solve_wires(&sys, None, true, &mut Budget::new(1), &Stop::default()).expect("runs");
    assert!(!s.report.ok && s.report.out_of_time, "{:?}", s.report);
    assert_eq!(s.report.failing, Vec::<usize>::new());
    assert_eq!((s.points[b], s.points[d]), (sys.points[b], at));
}

/// A curve that names more points than there are is left alone, however many it names.
#[test]
fn a_curve_past_the_last_point_is_left_out() {
    let mut sys = WireSystem::default();
    let (_, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0));
    for (first, len) in [(0, 3), (0, usize::MAX), (usize::MAX, 2), (9, 0)] {
        let shape = CurveShape::Through;
        sys.curves.push(WireCurve { first, len, shape });
    }
    let at = p(4.0, 0.0, 0.0);
    con(&mut sys, WireKind::Fix { at }, &[b]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    assert_eq!(s.points[b], at);
}

/// An arc fixed 5 mm up from where it stands, still an arc: its slots and the three fixes.
fn raised(sys: &mut WireSystem) -> ([usize; 3], [usize; 3]) {
    let was = [p(-5.0, 0.0, 9.0), p(0.0, 5.0, 9.0), p(5.0, 0.0, 9.0)];
    let slots = arc(sys, was[0], was[1], was[2]);
    let up = Vec3::new(0.0, 5.0, 0.0);
    let ids = [0, 1, 2].map(|i| con(sys, WireKind::Fix { at: was[i] + up }, &[slots[i]]));
    (slots, ids)
}

/// A curve that stands as moved is judged again once a point of it goes back. The raised arc's
/// top goes back with the flattened one it is measured from, onto the line between the ends
/// that moved up, so they go back too. Whichever arc is listed first.
#[test]
fn a_curve_is_judged_again_when_a_point_of_it_goes_back() {
    for flat_first in [true, false] {
        let mut sys = WireSystem::default();
        let early = flat_first.then(|| flattened(&mut sys, 0.0));
        let ([_, top, _], [start, _, end]) = raised(&mut sys);
        let ([_, pulled, _], flat) = early.unwrap_or_else(|| flattened(&mut sys, 0.0));
        // Of the places they are fixed at, (0, 10, 9) and (0, 0, 0).
        let value = 181.0_f64.sqrt();
        let between = con(&mut sys, WireKind::Distance { value }, &[top, pulled]);
        let s = solve(&sys, None);
        let mut want = vec![flat, between, start, end];
        want.sort_unstable();
        assert_eq!(failing(&s), want, "flat first: {flat_first}");
        assert_eq!(s.points, sys.points, "flat first: {flat_first}");
    }
}

/// The join that closed a line up is named, also where its points are solved with a group. One
/// that already held is not: it moved its points by a rounding at most.
#[test]
fn a_join_solved_with_a_group_is_named_when_it_breaks_a_curve() {
    let mut sys = WireSystem::default();
    let (a, b) = line(&mut sys, p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let (c, d) = line(&mut sys, p(1e-12, 0.0, 0.0), p(0.0, 3.0, 0.0));
    con(&mut sys, WireKind::Coincident, &[a, c]);
    let closes = con(&mut sys, WireKind::Coincident, &[a, b]);
    let group = con(&mut sys, WireKind::Distance { value: 3.0 }, &[a, d]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![closes, group]);
    assert_eq!(s.points, sys.points);
}

/// Two arcs are flattened by one shared point, the second with the help of a fix it would stand
/// without. Both are judged as they were placed, so the fix goes back whichever is listed first.
#[test]
fn the_order_of_the_curves_changes_nothing() {
    for second_first in [false, true] {
        let mut sys = WireSystem::default();
        let [a, m, b] = arc(
            &mut sys,
            p(-5.0, 0.0, 0.0),
            p(0.0, 5.0, 0.0),
            p(5.0, 0.0, 0.0),
        );
        let [_, n, d] = arc(
            &mut sys,
            p(-5.0, 20.0, 0.0),
            p(0.0, 25.0, 0.0),
            p(5.0, 20.0, 0.0),
        );
        fix(&mut sys, a);
        fix(&mut sys, b);
        let want = vec![
            con(&mut sys, WireKind::PointOnLine, &[m, a, b]),
            con(&mut sys, WireKind::Coincident, &[m, n]),
            con(
                &mut sys,
                WireKind::Fix {
                    at: p(5.0, -20.0, 0.0),
                },
                &[d],
            ),
        ];
        if second_first {
            sys.curves.reverse();
        }
        let s = solve(&sys, None);
        assert_eq!(failing(&s), want, "second first: {second_first}");
        assert_eq!(s.points, sys.points, "second first: {second_first}");
    }
}

/// A constraint between fixed places alone is judged like any other: a join of two and a fix
/// of one hold where they are met.
#[test]
fn a_join_or_fix_of_fixed_places_is_judged() {
    let (here, there) = (p(1.0, 2.0, 3.0), p(1.0, 2.0, 8.0));
    for (to, met) in [(here, true), (there, false)] {
        for (kind, operands) in [
            (WireKind::Coincident, vec![here, to]),
            (WireKind::Fix { at: to }, vec![here]),
            (WireKind::Distance { value: 0.0 }, vec![here, to]),
        ] {
            let mut sys = WireSystem::default();
            let operands = Some(operands.into_iter().map(Operand::Fixed).collect());
            sys.constraints.push(WireConstraint { kind, operands });
            let s = solve(&sys, None);
            assert_eq!(s.report.ok, met, "{kind:?}");
            assert_eq!(s.report.failing.is_empty(), met, "{kind:?}");
        }
    }
}

/// Every kind fails when it is given one point too few or too many, and the rest is solved.
#[test]
fn a_constraint_with_the_wrong_number_of_points_fails() {
    let plane = WirePlane::origin_square_to(Axis::Z);
    let (reversed, value) = (false, 1.0);
    let kinds = [
        WireKind::Coincident,
        WireKind::PointOnLine,
        WireKind::Fix {
            at: p(1.0, 1.0, 1.0),
        },
        WireKind::AlongAxis { axis: Axis::X },
        WireKind::Distance { value },
        WireKind::AxisDistance {
            axis: Axis::X,
            reversed,
            value,
        },
        WireKind::Angle {
            a_reversed: false,
            b_reversed: false,
            value,
        },
        WireKind::Radius { value },
        WireKind::Parallel,
        WireKind::Perpendicular,
        WireKind::Collinear,
        WireKind::Equal { arcs: false },
        WireKind::Equal { arcs: true },
        WireKind::Tangent {
            line_at_end: false,
            arc_at_end: false,
        },
        WireKind::ParallelToPlane { plane },
        WireKind::OnPlane { plane },
        WireKind::PlaneDistance {
            plane,
            reversed,
            value,
        },
        WireKind::PlaneAngle {
            plane,
            reversed,
            value,
        },
        WireKind::PointOnCurve,
    ];
    for kind in kinds {
        let (least, most) = kind.operands().map_or((3, 4), |n| (n, n));
        for count in [0, least - 1, most + 1] {
            let at = |i: usize| p(i as f64, (i * i) as f64, 1.0 + i as f64);
            let mut sys = dots(&(0..8).map(at).collect::<Vec<_>>());
            let wrong = con(&mut sys, kind, &(0..count).collect::<Vec<_>>());
            let to = p(9.0, 9.0, 9.0);
            con(&mut sys, WireKind::Fix { at: to }, &[7]);
            let s = solve(&sys, None);
            assert_eq!(failing(&s), vec![wrong], "{kind:?} of {count}");
            assert_eq!(s.points[..7], sys.points[..7], "{kind:?} of {count}");
            assert_eq!(s.points[7], to, "{kind:?} of {count}");
        }
    }
}

/// No point is placed where a sketch has none, with a curve or without: a fix or a join at such
/// a place fails, and so does a group that ends in one.
#[test]
fn no_point_is_placed_out_of_the_space() {
    for x in [f64::NAN, f64::INFINITY, -super::MAX_COORD, 1e300] {
        let far = p(0.0, x, 0.0);
        for fixed in [true, false] {
            let mut sys = dots(&[p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)]);
            let out = if fixed {
                con(&mut sys, WireKind::Fix { at: far }, &[0])
            } else {
                sys.constraints.push(WireConstraint {
                    kind: WireKind::Coincident,
                    operands: Some(vec![Operand::Fixed(far), Operand::Moving(0)]),
                });
                0
            };
            // The next one has the point to itself.
            let at = p(5.0, 0.0, 0.0);
            con(&mut sys, WireKind::Fix { at }, &[0]);
            con(&mut sys, WireKind::Distance { value: 2.0 }, &[0, 1]);
            let s = solve(&sys, None);
            assert_eq!(failing(&s), vec![out], "{far:?}");
            assert_eq!(s.points[0], at, "{far:?}");
            assert!((len(s.points[0], s.points[1]) - 2.0).abs() < 1e-6);
        }
    }
    let mut sys = dots(&[p(0.0, 0.9 * super::MAX_COORD, 0.0), p(0.0, 0.0, 0.0)]);
    let reversed = false;
    let past = WireKind::AxisDistance {
        axis: Axis::Y,
        reversed,
        value: 0.2 * super::MAX_COORD,
    };
    fix(&mut sys, 0);
    let past = con(&mut sys, past, &[0, 1]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![past]);
    assert_eq!(s.points, sys.points);
    // A join with a point that is no number places neither there.
    for ends in [[0, 1], [1, 0]] {
        let mut sys = dots(&[p(0.0, f64::NAN, 0.0), p(0.0, 0.0, 0.0)]);
        let join = con(&mut sys, WireKind::Coincident, &ends);
        let s = solve(&sys, None);
        assert_eq!(s.points[1], sys.points[1]);
        assert!(s.report.ok && s.points[0] == s.points[1] || failing(&s) == [join]);
    }
    // Points that are out of it already are not moved to another place out there. Alone they
    // are asked nothing, and one is brought back in by a fix.
    let far = super::MAX_COORD;
    let mut sys = dots(&[
        p(2.0 * far, 0.0, 0.0),
        p(3.0 * far, 0.0, 0.0),
        p(far, f64::NAN, 0.0),
    ]);
    assert!(solve(&sys, None).report.ok);
    let join = con(&mut sys, WireKind::Coincident, &[0, 1]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![join]);
    assert_eq!(s.points[..2], sys.points[..2]);
    let o = p(0.0, 0.0, 0.0);
    con(&mut sys, WireKind::Fix { at: o }, &[1]);
    let s = solve(&sys, None);
    assert!(s.report.ok, "{:?}", s.report);
    assert_eq!(s.points[..2], [o, o]);
}

/// Of the fixes that hold one point apart, those are named that it doesn't meet where it stays,
/// in whatever order they are listed.
#[test]
fn clashing_fixes_are_named_alike_in_any_order() {
    let (was, one, two) = (p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    for (places, unmet) in [
        ([one, two], vec![0, 1]),
        ([two, one], vec![0, 1]),
        ([was, one], vec![1]),
        ([one, was], vec![0]),
    ] {
        let mut sys = dots(&[was]);
        for at in places {
            con(&mut sys, WireKind::Fix { at }, &[0]);
        }
        let s = solve(&sys, None);
        assert!(!s.report.ok);
        assert_eq!(failing(&s), unmet, "{places:?}");
        assert_eq!(s.points, sys.points, "{places:?}");
    }
    // One that the point meets to a rounding is met, whatever the other asks.
    let mut sys = dots(&[p(0.1 + 0.2, 0.0, 0.0)]);
    for x in [0.3, 1.0] {
        let at = p(x, 0.0, 0.0);
        con(&mut sys, WireKind::Fix { at }, &[0]);
    }
    assert_eq!(failing(&solve(&sys, None)), vec![1]);
    // Each is met where the point stands, and yet they are too far apart: both are named.
    // Closer together they are no clash.
    for (x, unmet) in [(0.9, vec![0, 1]), (0.25, vec![])] {
        let mut sys = dots(&[was]);
        for x in [-x, x] {
            let at = p(x * super::ACCEPT, 0.0, 0.0);
            con(&mut sys, WireKind::Fix { at }, &[0]);
        }
        assert_eq!(failing(&solve(&sys, None)), unmet, "{x}");
    }
    // Two points each fixed where it stands can't be joined: that is what fails.
    let mut sys = dots(&[one, two]);
    fix(&mut sys, 0);
    fix(&mut sys, 1);
    let join = con(&mut sys, WireKind::Coincident, &[0, 1]);
    let s = solve(&sys, None);
    assert_eq!(failing(&s), vec![join]);
    assert_eq!(s.points, sys.points);
}
