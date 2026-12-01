// Written for solidcorex. Apache-2.0.
//! The 2-D solve's truths (research 79 §6 and §33, SK3a): closed-form triangles and circle
//! points, rigid-motion invariance, the same bits twice, inconsistent distances reported with
//! their rows at the least-squares point, and the budget and stop ending the solve cleanly.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_sketch::{
    Constraint, Degenerate, End, Path, PointVar, Prepare, ResidualError, SolveError, StartError,
    System, SystemError, solve, solve_with,
};

fn run(system: &System, start: &[f64]) -> Result<scx_sketch::Solved, SolveError> {
    solve(
        system,
        start,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// SK3a's solve: every free variable an unknown of LM (the tests below that assert LM's
/// structure or work use it; SK3b's construction leaves those systems no LM work).
fn run_as_given(system: &System, start: &[f64]) -> Result<scx_sketch::Solved, SolveError> {
    solve_with(
        system,
        start,
        Resolution::DEFAULT,
        Prepare::AsGiven,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn at(x: &[f64], p: PointVar) -> (f64, f64) {
    (x[p.x.index()], x[p.y.index()])
}

fn dist(x: &[f64], a: PointVar, b: PointVar) -> f64 {
    let (ax, ay) = at(x, a);
    let (bx, by) = at(x, b);
    ((bx - ax) * (bx - ax) + (by - ay) * (by - ay)).sqrt()
}

/// `A` fixed at the origin, `B` level with it, and three distances: the 3-4-5 triangle.
fn triangle() -> (System, [PointVar; 3]) {
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.point();
    let c = s.point();
    s.add(Constraint::Horizontal { a, b }).unwrap();
    s.add(Constraint::Distance {
        a,
        b,
        distance: 5.0,
    })
    .unwrap();
    s.add(Constraint::Distance {
        a: b,
        b: c,
        distance: 3.0,
    })
    .unwrap();
    s.add(Constraint::Distance {
        a,
        b: c,
        distance: 4.0,
    })
    .unwrap();
    (s, [a, b, c])
}

#[test]
fn three_distances_give_the_closed_form_triangle() {
    let (s, [_, b, c]) = triangle();
    let start = [0.0, 0.0, 4.5, 0.3, 3.0, 2.0];
    let out = run_as_given(&s, &start).unwrap();
    // C = ((b² + c² - a²) / 2c, +sqrt(b² - x²)) = (3.2, 2.4), the side of the start.
    let (bx, by) = at(&out.values, b);
    let (cx, cy) = at(&out.values, c);
    for (got, want) in [(bx, 5.0), (by, 0.0), (cx, 3.2), (cy, 2.4)] {
        assert!((got - want).abs() < 1e-12, "{got} vs {want}");
    }
    assert!(out.residual < 1e-12);
    // The interval evaluation proves every residual within the zone.
    let bound = out.bound.expect("certified").mm();
    assert!(bound <= Resolution::DEFAULT.zone().mm());
    assert_eq!(out.components.len(), 1);
    let comp = out.components[0];
    assert_eq!((comp.unknowns, comp.rows, comp.constraints), (4, 4, 4));
    assert_eq!(comp.path, Path::Dense);
    assert!(comp.iterations <= 20, "{comp:?}");

    // Started below the base, the triangle is mirrored.
    let out = run(&s, &[0.0, 0.0, 4.5, 0.3, 3.0, -2.0]).unwrap();
    let (cx, cy) = at(&out.values, c);
    assert!((cx - 3.2).abs() < 1e-12 && (cy + 2.4).abs() < 1e-12);
}

#[test]
fn a_point_on_a_circle_and_a_level_line() {
    // P on the unit circle through (1,0), (0,1), (-1,0), level with a fixed point at y = 0.6.
    let mut s = System::new();
    let p = s.point();
    let a = s.fixed_point();
    let b = s.fixed_point();
    let c = s.fixed_point();
    let h = s.fixed_point();
    s.add(Constraint::PointOnCircle { p, a, b, c }).unwrap();
    s.add(Constraint::Horizontal { a: h, b: p }).unwrap();
    let start = [0.5, 0.2, 1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 7.0, 0.6];
    let out = run(&s, &start).unwrap();
    let (px, py) = at(&out.values, p);
    assert!(
        (px - 0.8).abs() < 1e-12 && (py - 0.6).abs() < 1e-12,
        "{px} {py}"
    );
    assert!(out.bound.is_some());
}

/// A free triangle: three points, three distances, no fixing (rigid motions stay free).
fn free_triangle(d: [f64; 3]) -> (System, [PointVar; 3]) {
    let mut s = System::new();
    let a = s.point();
    let b = s.point();
    let c = s.point();
    s.add(Constraint::Distance {
        a,
        b,
        distance: d[0],
    })
    .unwrap();
    s.add(Constraint::Distance {
        a: b,
        b: c,
        distance: d[1],
    })
    .unwrap();
    s.add(Constraint::Distance {
        a,
        b: c,
        distance: d[2],
    })
    .unwrap();
    (s, [a, b, c])
}

#[test]
fn a_rigid_motion_of_the_start_moves_the_solution_with_it() {
    let (s, _) = free_triangle([5.0, 3.0, 4.0]);
    let start = [0.1, -0.2, 4.4, 0.5, 3.3, 2.9];
    let base = run(&s, &start).unwrap();
    let (cs, sn) = (fmath::cos(0.7), fmath::sin(0.7));
    let (tx, ty) = (123.25, -40.5);
    let moved = |x: &[f64]| -> Vec<f64> {
        x.chunks(2)
            .flat_map(|p| [cs * p[0] - sn * p[1] + tx, sn * p[0] + cs * p[1] + ty])
            .collect()
    };
    let out = run(&s, &moved(&start)).unwrap();
    let want = moved(&base.values);
    for (got, want) in out.values.iter().zip(&want) {
        assert!((got - want).abs() < 1e-9, "{got} vs {want}");
    }
    // Levenberg's damping moves the free motions least: the solution stays near the start
    // (its centroid moves by less than the residuals' size).
    let centroid = |x: &[f64]| ((x[0] + x[2] + x[4]) / 3.0, (x[1] + x[3] + x[5]) / 3.0);
    let (c0, c1) = (centroid(&start), centroid(&base.values));
    assert!((c0.0 - c1.0).abs() < 0.5 && (c0.1 - c1.1).abs() < 0.5);
}

#[test]
fn the_same_system_solved_twice_gives_the_same_bits() {
    let (s, _) = grid(12);
    let start = grid_start(12);
    let one = run(&s, &start).unwrap();
    let two = run(&s, &start).unwrap();
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&one.values), bits(&two.values));
    assert_eq!(one.components, two.components);
}

#[test]
fn inconsistent_distances_report_their_rows_at_the_least_squares_point() {
    // |AB| = |BC| = 1 and |AC| = 3 cannot all hold. The least-squares point is collinear
    // with |AB| = |BC| = 4/3: every residual is ±1/3.
    let (s, [a, b, c]) = free_triangle([1.0, 1.0, 3.0]);
    let start = [0.0, 0.0, 1.2, 0.4, 2.5, 0.0];
    let err = run(&s, &start).unwrap_err();
    let SolveError::Inconsistent {
        best,
        residual,
        unmet,
        ..
    } = err
    else {
        panic!("{err:?}")
    };
    assert_eq!(unmet.len(), 3);
    for (k, u) in unmet.iter().enumerate() {
        assert_eq!(u.constraint.index(), k);
        assert!((u.residual - 1.0 / 3.0).abs() < 1e-9, "{u:?}");
    }
    assert!((residual - 1.0 / 3.0).abs() < 1e-9);
    assert!((dist(&best, a, b) - 4.0 / 3.0).abs() < 1e-9);
    assert!((dist(&best, b, c) - 4.0 / 3.0).abs() < 1e-9);
    assert!((dist(&best, a, c) - 8.0 / 3.0).abs() < 1e-9);
}

#[test]
fn an_unmet_constraint_on_fixed_points_is_inconsistent() {
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.fixed_point();
    s.add(Constraint::Horizontal { a, b }).unwrap();
    let err = run(&s, &[0.0, 0.0, 1.0, 2.0]).unwrap_err();
    let SolveError::Inconsistent { unmet, .. } = err else {
        panic!("{err:?}")
    };
    assert_eq!(unmet.len(), 1);
    assert_eq!(unmet[0].residual, 2.0);
}

#[test]
fn the_budget_ends_the_solve_cleanly() {
    let (s, _) = triangle();
    let start = [0.0, 0.0, 4.5, 0.3, 3.0, 2.0];
    let full = run_as_given(&s, &start).unwrap();
    let trials: u64 = full.components.iter().map(|c| u64::from(c.trials)).sum();
    // Exactly enough work completes with the same values.
    let mut budget = Budget::new(trials);
    let out = solve_with(
        &s,
        &start,
        Resolution::DEFAULT,
        Prepare::AsGiven,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(out.values, full.values);
    assert_eq!(budget.used(), trials);
    // One unit less stops at the best iterate so far, with the values and the limit.
    let mut budget = Budget::new(trials - 1);
    let err = solve_with(
        &s,
        &start,
        Resolution::DEFAULT,
        Prepare::AsGiven,
        &mut budget,
        &Stop::new(),
    )
    .unwrap_err();
    let SolveError::Exhausted {
        best,
        residual,
        limit,
    } = err
    else {
        panic!("{err:?}")
    };
    assert_eq!(limit, trials - 1);
    assert_eq!(best.len(), start.len());
    assert!(residual.is_finite() && residual > 0.0);
    // No work at all stops before the first trial, at the start.
    let err = solve_with(
        &s,
        &start,
        Resolution::DEFAULT,
        Prepare::AsGiven,
        &mut Budget::new(0),
        &Stop::new(),
    );
    let Err(SolveError::Exhausted { best, .. }) = err else {
        panic!("{err:?}")
    };
    assert_eq!(best, start);
}

#[test]
fn a_set_stop_cancels_the_solve() {
    let (s, _) = triangle();
    let stop = Stop::new();
    stop.set();
    let err = solve(
        &s,
        &[0.0, 0.0, 4.5, 0.3, 3.0, 2.0],
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &stop,
    );
    assert_eq!(err, Err(SolveError::Cancelled));
}

#[test]
fn a_start_with_no_residual_is_refused_typed() {
    // A point on the "line" through two coincident points: SK1's typed degeneracy.
    let mut s = System::new();
    let p = s.point();
    let a = s.fixed_point();
    let b = s.fixed_point();
    s.add(Constraint::Horizontal { a: p, b: a }).unwrap();
    s.add(Constraint::PointOnLine { p, a, b }).unwrap();
    let err = run(&s, &[0.5, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap_err();
    let SolveError::Degenerate { constraint, cause } = err else {
        panic!("{err:?}")
    };
    assert_eq!(constraint.index(), 1);
    assert!(matches!(
        cause,
        ResidualError::Degenerate(Degenerate::CoincidentLinePoints)
    ));

    assert_eq!(
        run(&s, &[0.0; 5]),
        Err(SolveError::Start(StartError::Length {
            expected: 6,
            given: 5
        }))
    );
    let err = run(&s, &[0.0, f64::NAN, 0.0, 0.0, 1.0, 0.0]).unwrap_err();
    assert!(matches!(err, SolveError::Start(StartError::NotFinite { var }) if var.index() == 1));
}

#[test]
fn a_distance_whose_points_meet_still_solves() {
    // The two points start coincident: the distance's value exists, its derivative does not.
    // The row is dropped for that iteration; the horizontal and the fixed point steer on.
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.point();
    s.add(Constraint::Horizontal { a, b }).unwrap();
    s.add(Constraint::Vertical { a, b }).unwrap();
    s.add(Constraint::Distance {
        a,
        b,
        distance: 0.0,
    })
    .unwrap();
    let out = run_as_given(&s, &[2.0, 3.0, 2.0, 3.0]).unwrap();
    assert_eq!(out.values, vec![2.0, 3.0, 2.0, 3.0]);
    assert_eq!(out.components[0].end, End::Zero);
}

#[test]
fn bad_constraints_are_refused_when_added() {
    let mut s = System::new();
    let a = s.point();
    let b = s.point();
    assert_eq!(
        s.add(Constraint::Distance {
            a,
            b,
            distance: -1.0
        }),
        Err(SystemError::BadDistance { distance: -1.0 })
    );
    assert!(matches!(
        s.add(Constraint::Distance {
            a,
            b,
            distance: f64::INFINITY
        }),
        Err(SystemError::BadDistance { .. })
    ));
    let mut other = System::new();
    let _ = other.point();
    let _ = other.point();
    let far = other.point();
    assert_eq!(
        s.add(Constraint::Coincident { a, b: far }),
        Err(SystemError::UnknownVar { index: 4 })
    );
}

/// An `m × m` lattice of points 10 apart: distances to the right and downward neighbours,
/// both diagonals in every cell (rigid), the first point fixed and its right neighbour
/// level with it.
fn grid(m: usize) -> (System, Vec<PointVar>) {
    let mut s = System::new();
    let mut pts = Vec::new();
    for k in 0..m * m {
        pts.push(if k == 0 { s.fixed_point() } else { s.point() });
    }
    let p = |i: usize, j: usize| pts[i * m + j];
    let diag = 10.0 * 2.0_f64.sqrt();
    for i in 0..m {
        for j in 0..m {
            if j + 1 < m {
                s.add(Constraint::Distance {
                    a: p(i, j),
                    b: p(i, j + 1),
                    distance: 10.0,
                })
                .unwrap();
            }
            if i + 1 < m {
                s.add(Constraint::Distance {
                    a: p(i, j),
                    b: p(i + 1, j),
                    distance: 10.0,
                })
                .unwrap();
            }
            if i + 1 < m && j + 1 < m {
                s.add(Constraint::Distance {
                    a: p(i, j),
                    b: p(i + 1, j + 1),
                    distance: diag,
                })
                .unwrap();
                s.add(Constraint::Distance {
                    a: p(i, j + 1),
                    b: p(i + 1, j),
                    distance: diag,
                })
                .unwrap();
            }
        }
    }
    s.add(Constraint::Horizontal {
        a: p(0, 0),
        b: p(0, 1),
    })
    .unwrap();
    (s, pts)
}

/// The lattice's start: each point off its place by up to 0.8 (a fixed pattern).
fn grid_start(m: usize) -> Vec<f64> {
    let mut x = Vec::new();
    for i in 0..m {
        for j in 0..m {
            let k = (i * m + j) as f64;
            let (dx, dy) = if i + j == 0 {
                (0.0, 0.0)
            } else {
                (0.8 * fmath::sin(1.3 * k), 0.8 * fmath::cos(2.1 * k))
            };
            x.push(10.0 * j as f64 + dx);
            x.push(-10.0 * i as f64 + dy);
        }
    }
    x
}

#[test]
fn a_large_lattice_solves_on_the_sparse_path() {
    let m = 12;
    let (s, pts) = grid(m);
    let out = run_as_given(&s, &grid_start(m)).unwrap();
    assert_eq!(out.components.len(), 1);
    let comp = out.components[0];
    assert_eq!(comp.path, Path::Sparse, "{comp:?}");
    assert!(comp.fill < comp.unknowns * (comp.unknowns + 1) / 2);
    // Rigid with one point fixed and one direction set: the lattice is the exact square one.
    for i in 0..m {
        for j in 0..m {
            let (x, y) = at(&out.values, pts[i * m + j]);
            assert!((x - 10.0 * j as f64).abs() < 1e-9, "{i} {j} {x}");
            assert!((y + 10.0 * i as f64).abs() < 1e-9, "{i} {j} {y}");
        }
    }
    assert!(out.bound.is_some());
}

#[test]
fn independent_parts_are_solved_as_components_in_constraint_order() {
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.point();
    let c = s.fixed_point();
    let d = s.point();
    let e = s.point();
    // Constraint 0 joins c and d; 1 joins a and b; 2 joins d and e. Components: {0, 2}, {1}.
    s.add(Constraint::Distance {
        a: c,
        b: d,
        distance: 2.0,
    })
    .unwrap();
    s.add(Constraint::Coincident { a, b }).unwrap();
    s.add(Constraint::Distance {
        a: d,
        b: e,
        distance: 1.0,
    })
    .unwrap();
    let out = run_as_given(&s, &[0.0, 0.0, 0.5, 0.5, 10.0, 0.0, 11.0, 0.5, 12.0, 0.5]).unwrap();
    let firsts: Vec<usize> = out.components.iter().map(|c| c.first.index()).collect();
    assert_eq!(firsts, vec![0, 1]);
    assert_eq!(out.components[0].constraints, 2);
    assert_eq!(out.components[0].unknowns, 4);
    // A damped step meets a linear constraint to rounding, not necessarily exactly.
    let (bx, by) = at(&out.values, b);
    assert!(bx.abs() < 1e-15 && by.abs() < 1e-15);
    assert!((dist(&out.values, c, d) - 2.0).abs() < 1e-12);
    assert!((dist(&out.values, d, e) - 1.0).abs() < 1e-12);
}

#[test]
fn the_rigid_lattice_is_constructed_point_by_point() {
    // SK3b: every point but the fixed one meets two circles (or a circle and its level line)
    // on placed neighbours, so LM has nothing left; the diagonals confirm each placement.
    let m = 12;
    let (s, pts) = grid(m);
    let out = run(&s, &grid_start(m)).unwrap();
    assert!(out.components.is_empty(), "{:?}", out.components);
    assert_eq!(out.construction.placed as usize, m * m - 1);
    assert_eq!(out.construction.unknowns, 0);
    for i in 0..m {
        for j in 0..m {
            let (x, y) = at(&out.values, pts[i * m + j]);
            assert!((x - 10.0 * j as f64).abs() < 1e-9, "{i} {j} {x}");
            assert!((y + 10.0 * i as f64).abs() < 1e-9, "{i} {j} {y}");
        }
    }
    assert!(out.bound.is_some());
}

/// An angle turned from a level reference line shorter than the zone (replay's `#length=6.36e-8`
/// rows, the pin's #11001): the reference's direction is held by its level, not by its length, so
/// the turned line's free end slides on the ray the turn gives and the angle is met by
/// construction. A tiny move of the reference's end never spins it, and its sense is kept, also
/// when it points the other way along the level.
#[test]
fn an_angle_from_a_short_level_reference_turns_from_its_held_direction() {
    let scene = |len: f64| {
        let mut s = System::new();
        let o = s.fixed_point();
        let e = s.point();
        let f = s.point();
        s.add(Constraint::Horizontal { a: o, b: e }).unwrap();
        let angle = 30f64.to_radians();
        s.add(Constraint::Angle {
            a0: o,
            b0: e,
            a1: o,
            b1: f,
            angle,
        })
        .unwrap();
        let mut x = vec![0.0; 6];
        x[e.x.index()] = len;
        // The arm on the references side, as the pins test turns it with the reference.
        x[f.x.index()] = 12.0 * len.signum();
        x[f.y.index()] = 10.0 * len.signum();
        (s, x, e, f, angle)
    };
    for len in [6.36e-8, 1e-7, 1.0, -6.36e-8] {
        let (s, x, e, f, angle) = scene(len);
        let v = run(&s, &x).unwrap().values;
        let ex = v[e.x.index()];
        assert!(ex * len > 0.0, "{len}: the reference turned round to {ex}");
        let turn = fmath::atan2(v[f.y.index()], v[f.x.index()]) - fmath::atan2(v[e.y.index()], ex);
        let off = (turn - angle).rem_euclid(std::f64::consts::TAU);
        assert!(off.min(std::f64::consts::TAU - off) < 1e-9, "{len}: {turn}");
    }
    // The arm starting behind the turned ray (the reference pointing the other way): the
    // reduction leaves the turn to the iteration, which cannot turn the tiny reference round
    // to meet it, so it is refused by name, never reported as a conflict.
    let (s, mut x, _, f, _) = scene(-6.36e-8);
    x[f.x.index()] = 12.0;
    x[f.y.index()] = 10.0;
    let err = run(&s, &x).unwrap_err();
    let SolveError::Degenerate { constraint, cause } = err else {
        panic!("{err}");
    };
    assert_eq!(constraint.index(), 1);
    assert_eq!(cause, ResidualError::Degenerate(Degenerate::ShortLine));
}

/// An angle from a level line whose solution needs the line's other sense: the turned arm's
/// end is held 1 mm from a point on the ray turned from the level's opposite direction. The
/// reduction's turn kept the start's sense and cannot reach it, so the solve retries with the
/// angle left to the iteration, which turns the level round: a solution, never a conflict.
#[test]
fn an_angle_from_a_level_line_finds_the_sense_the_start_did_not_have() {
    let (sin, cos) = fmath::sin_cos(30f64.to_radians());
    for (ex, far) in [(1.0, 20.0), (1.0, 2.0), (6.36e-8, 20.0)] {
        let mut s = System::new();
        let o = s.fixed_point();
        let e = s.point();
        let f = s.point();
        let q = s.fixed_point();
        s.add(Constraint::Horizontal { a: o, b: e }).unwrap();
        s.add(Constraint::Angle {
            a0: o,
            b0: e,
            a1: o,
            b1: f,
            angle: 30f64.to_radians(),
        })
        .unwrap();
        s.add(Constraint::Distance {
            a: f,
            b: q,
            distance: 1.0,
        })
        .unwrap();
        let mut x = vec![0.0; 8];
        x[e.x.index()] = ex;
        x[f.x.index()] = 12.0;
        x[f.y.index()] = 10.0;
        x[q.x.index()] = -cos * far;
        x[q.y.index()] = -sin * far;
        let v = run(&s, &x).unwrap().values;
        assert!(v[e.x.index()] < 0.0, "{ex} {far}: {v:?}");
        assert!((dist(&v, f, q) - 1.0).abs() < 1e-9, "{ex} {far}: {v:?}");
        let (fx, fy) = at(&v, f);
        assert!(
            (fx * sin - fy * cos).abs() < 1e-9 && fx < 0.0,
            "{ex} {far}: {v:?}"
        );
    }
}
