// Written for solidcorex. Apache-2.0.
//! Least motion's truths (research 79 §6 and §39, SK3c): the refined solution is the one
//! nearest the start, against closed forms (a point and a line, a point and a circle, a
//! midpoint, a distance between two free points, a class mean), the first-order optimality
//! condition on a nonlinear case, and the solve's contracts (determinism, parts, budget).
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, powi, sin};
use scx_num::units::Resolution;
use scx_sketch::{
    Constraint, MotionEnd, Objective, PointVar, Prepare, SolveError, Solved, System, solve_for,
    solve_part_for,
};

fn run(s: &System, x0: &[f64], prepare: Prepare, objective: Objective) -> Solved {
    solve_for(
        s,
        x0,
        Resolution::DEFAULT,
        prepare,
        objective,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn at(x: &[f64], p: PointVar) -> (f64, f64) {
    (x[p.x.index()], x[p.y.index()])
}

fn near(a: (f64, f64), b: (f64, f64), tol: f64) {
    assert!(
        (a.0 - b.0).abs() <= tol && (a.1 - b.1).abs() <= tol,
        "{a:?} != {b:?}"
    );
}

/// `|x - x0|` over every variable.
fn moved(x: &[f64], x0: &[f64]) -> f64 {
    x.iter()
        .zip(x0)
        .map(|(a, b)| (a - b) * (a - b))
        .sum::<f64>()
        .sqrt()
}

const BOTH: [Prepare; 2] = [Prepare::Construct, Prepare::AsGiven];

/// The truth of SK3c's row: a point held on a line moves to the foot of the perpendicular,
/// the closed form for one point and one line.
#[test]
fn a_point_moves_to_the_foot_on_a_new_line() {
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.fixed_point();
    let p = s.point();
    s.add(Constraint::PointOnLine { p, a, b }).unwrap();
    // The line y = 3x/4; P = (3, 1) projects to t = (3*4 + 1*3)/25 = 0.6 along (4, 3).
    let x0 = [0.0, 0.0, 4.0, 3.0, 3.0, 1.0];
    for prepare in BOTH {
        let r = run(&s, &x0, prepare, Objective::LeastMotion);
        near(at(&r.values, p), (2.4, 1.8), 1e-13);
        assert_eq!(r.motion.len(), 1);
        assert_eq!(r.motion[0].end, MotionEnd::Converged);
        assert!((r.motion[0].moved - hypot(0.6f64, 0.8)).abs() < 1e-13);
        assert!(r.bound.is_some());
    }
}

/// A point at a distance from a fixed point moves radially onto the circle.
#[test]
fn a_point_moves_radially_onto_a_circle() {
    let mut s = System::new();
    let a = s.fixed_point();
    let p = s.point();
    s.add(Constraint::Distance {
        a,
        b: p,
        distance: 2.0,
    })
    .unwrap();
    // |P - A| = 5 along (3, 4)/5: the nearest point is A + 2 (3, 4)/5.
    let x0 = [1.0, 2.0, 4.0, 6.0];
    for prepare in BOTH {
        let r = run(&s, &x0, prepare, Objective::LeastMotion);
        near(at(&r.values, p), (1.0 + 1.2, 2.0 + 1.6), 1e-13);
    }
}

/// Two free points a distance apart: each takes half of the correction along their line, the
/// closed form, and the plain solve (LM's damping also splits it) is no nearer.
#[test]
fn a_distance_between_free_points_is_shared_equally() {
    let mut s = System::new();
    let a = s.point();
    let p = s.point();
    s.add(Constraint::Distance {
        a,
        b: p,
        distance: 1.0,
    })
    .unwrap();
    let x0 = [0.0, 0.0, 3.0, 4.0];
    let least = run(&s, &x0, Prepare::Construct, Objective::LeastMotion);
    near(at(&least.values, a), (1.2, 1.6), 1e-13);
    near(at(&least.values, p), (1.8, 2.4), 1e-13);
    let plain = run(&s, &x0, Prepare::Construct, Objective::Feasible);
    assert!(plain.motion.is_empty());
    assert!(moved(&least.values, &x0) <= moved(&plain.values, &x0) + 1e-12);
    assert!((moved(&least.values, &x0) - 8f64.sqrt()).abs() < 1e-12);
}

/// A midpoint constraint on three free points: the minimal move in the weighted metric
/// (the midpoint, a point held on its segment, weighs `w = 1/100`) is
/// `W⁻¹Jᵀ(JW⁻¹Jᵀ)⁻¹ r` with `JW⁻¹Jᵀ = 1/4 + 1/4 + 100`: here `A, B += r/201` and
/// `M -= 200r/201` for the residual `r = M - (A + B)/2 = (1, 2)`. The midpoint slides.
#[test]
fn a_midpoint_moves_all_three_points() {
    let mut s = System::new();
    let [a, b, m] = [s.point(), s.point(), s.point()];
    s.add(Constraint::Midpoint { m, a, b }).unwrap();
    let x0 = [0.0, 0.0, 4.0, 0.0, 3.0, 2.0];
    for prepare in BOTH {
        let r = run(&s, &x0, prepare, Objective::LeastMotion);
        near(at(&r.values, a), (1.0 / 201.0, 2.0 / 201.0), 1e-13);
        near(at(&r.values, b), (4.0 + 1.0 / 201.0, 2.0 / 201.0), 1e-13);
        near(
            at(&r.values, m),
            (3.0 - 200.0 / 201.0, 2.0 - 400.0 / 201.0),
            1e-13,
        );
    }
}

/// A class of equal coordinates moves to its mean: SK3b's construction keeps the root's
/// start (35.2.3), least motion releases it.
#[test]
fn a_class_takes_the_mean_not_the_roots_start() {
    let mut s = System::new();
    let [p, q] = [s.point(), s.point()];
    s.add(Constraint::Horizontal { a: p, b: q }).unwrap();
    let x0 = [0.0, 1.0, 5.0, 3.0];
    let plain = run(&s, &x0, Prepare::Construct, Objective::Feasible);
    assert_eq!(at(&plain.values, p), (0.0, 1.0));
    assert_eq!(at(&plain.values, q), (5.0, 1.0));
    for prepare in BOTH {
        let r = run(&s, &x0, prepare, Objective::LeastMotion);
        near(at(&r.values, p), (0.0, 2.0), 1e-14);
        near(at(&r.values, q), (5.0, 2.0), 1e-14);
    }
}

/// Redundant (consistent, dependent) rows do not disturb it.
#[test]
fn dependent_rows_are_dropped_not_doubled() {
    let mut s = System::new();
    let [p, q] = [s.point(), s.point()];
    for _ in 0..3 {
        s.add(Constraint::Horizontal { a: p, b: q }).unwrap();
    }
    let x0 = [0.0, 1.0, 5.0, 3.0];
    let r = run(&s, &x0, Prepare::AsGiven, Objective::LeastMotion);
    near(at(&r.values, p), (0.0, 2.0), 1e-13);
    near(at(&r.values, q), (5.0, 2.0), 1e-13);
}

/// The first-order optimality condition on a nonlinear flexible chain: `x - x0` lies in the
/// span of the constraints' gradients. A is fixed, B is 5 from A, C is 3 from B.
#[test]
fn the_displacement_is_a_combination_of_the_gradients() {
    let mut s = System::new();
    let a = s.fixed_point();
    let [b, c] = [s.point(), s.point()];
    let d = |a, b, distance| Constraint::Distance { a, b, distance };
    s.add(d(a, b, 5.0)).unwrap();
    s.add(d(b, c, 3.0)).unwrap();
    let x0 = [0.0, 0.0, 4.0, 4.0, 6.0, 6.5];
    let r = run(&s, &x0, Prepare::Construct, Objective::LeastMotion);
    let x = &r.values;
    let (bx, by) = at(x, b);
    let (cx, cy) = at(x, c);
    assert!((hypot(bx, by) - 5.0).abs() < 1e-12);
    assert!((hypot(cx - bx, cy - by) - 3.0).abs() < 1e-12);
    // Gradient rows over (Bx, By, Cx, Cy).
    let (u1x, u1y) = (bx / 5.0, by / 5.0);
    let (u2x, u2y) = ((cx - bx) / 3.0, (cy - by) / 3.0);
    let g1 = [u1x, u1y, 0.0, 0.0];
    let g2 = [-u2x, -u2y, u2x, u2y];
    let e: Vec<f64> = (2..6).map(|i| x[i] - x0[i]).collect();
    let dot = |p: &[f64], q: &[f64]| p.iter().zip(q).map(|(a, b)| a * b).sum::<f64>();
    let (a11, a12, a22) = (dot(&g1, &g1), dot(&g1, &g2), dot(&g2, &g2));
    let (r1, r2) = (dot(&g1, &e), dot(&g2, &e));
    let det = a11 * a22 - a12 * a12;
    let (l1, l2) = ((r1 * a22 - r2 * a12) / det, (a11 * r2 - a12 * r1) / det);
    let miss: f64 = (0..4)
        .map(|i| powi(e[i] - l1 * g1[i] - l2 * g2[i], 2))
        .sum::<f64>()
        .sqrt();
    assert!(miss < 1e-10, "off the gradients' span by {miss}");
    // And it is no farther than the plain solve's solution.
    let plain = run(&s, &x0, Prepare::Construct, Objective::Feasible);
    assert!(moved(x, &x0) <= moved(&plain.values, &x0) + 1e-12);
}

/// Rigid-motion invariance of the nearest point, determinism, and fixed points never moving.
#[test]
fn rotation_determinism_and_fixed_points() {
    let build = || {
        let mut s = System::new();
        let a = s.fixed_point();
        let p = s.point();
        s.add(Constraint::Distance {
            a,
            b: p,
            distance: 2.0,
        })
        .unwrap();
        (s, p)
    };
    let (s, p) = build();
    let x0 = [1.0, 2.0, 4.0, 6.0];
    let r = run(&s, &x0, Prepare::Construct, Objective::LeastMotion);
    let again = run(&s, &x0, Prepare::Construct, Objective::LeastMotion);
    let bits = |v: &[f64]| v.iter().map(|e| e.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&r.values), bits(&again.values));
    assert_eq!(&r.values[..2], &x0[..2]);
    // Rotate the whole problem by 0.7 rad about the origin.
    let (sn, cs) = (sin(0.7), cos(0.7));
    let rot = |(x, y): (f64, f64)| (cs * x - sn * y, sn * x + cs * y);
    let (ax, ay) = rot((1.0, 2.0));
    let (px, py) = rot((4.0, 6.0));
    let rotated = run(
        &s,
        &[ax, ay, px, py],
        Prepare::Construct,
        Objective::LeastMotion,
    );
    near(at(&rotated.values, p), rot(at(&r.values, p)), 1e-12);
}

/// Parts refined alone merge to the whole solve, bit for bit.
#[test]
fn parts_refine_alone_to_the_whole_solve() {
    let mut s = System::new();
    let [a, p] = [s.point(), s.point()];
    let [u, v] = [s.point(), s.point()];
    s.add(Constraint::Distance {
        a,
        b: p,
        distance: 1.0,
    })
    .unwrap();
    s.add(Constraint::Horizontal { a: u, b: v }).unwrap();
    let x0 = [0.0, 0.0, 3.0, 4.0, 0.0, 1.0, 5.0, 3.0];
    let whole = run(&s, &x0, Prepare::Construct, Objective::LeastMotion);
    assert_eq!(whole.motion.len(), 2);
    let mut merged = x0.to_vec();
    for part in s.parts() {
        let r = solve_part_for(
            &s,
            &part,
            &x0,
            Resolution::DEFAULT,
            Prepare::Construct,
            Objective::LeastMotion,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        for v in part.vars() {
            merged[v.index()] = r.values[v.index()];
        }
    }
    let bits = |v: &[f64]| v.iter().map(|e| e.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&merged), bits(&whole.values));
}

/// Budget: refinement steps are charged; the exact count completes and one less is
/// `Exhausted` with a feasible best.
#[test]
fn refinement_is_charged_and_a_halt_keeps_a_feasible_best() {
    let mut s = System::new();
    let a = s.fixed_point();
    let p = s.point();
    s.add(Constraint::Distance {
        a,
        b: p,
        distance: 2.0,
    })
    .unwrap();
    let x0 = [1.0, 2.0, 4.0, 6.0];
    let mut full = Budget::unlimited();
    let r = solve_for(
        &s,
        &x0,
        Resolution::DEFAULT,
        Prepare::Construct,
        Objective::LeastMotion,
        &mut full,
        &Stop::new(),
    )
    .unwrap();
    let steps = u64::from(r.motion[0].trials);
    assert!(steps >= 1);
    assert!(full.used() >= steps);
    let mut exact = Budget::new(full.used());
    assert!(
        solve_for(
            &s,
            &x0,
            Resolution::DEFAULT,
            Prepare::Construct,
            Objective::LeastMotion,
            &mut exact,
            &Stop::new(),
        )
        .is_ok()
    );
    let mut short = Budget::new(full.used() - 1);
    match solve_for(
        &s,
        &x0,
        Resolution::DEFAULT,
        Prepare::Construct,
        Objective::LeastMotion,
        &mut short,
        &Stop::new(),
    ) {
        Err(SolveError::Exhausted { best, residual, .. }) => {
            assert!(residual <= Resolution::DEFAULT.zone().mm());
            let (px, py) = at(&best, p);
            assert!((hypot(px - 1.0, py - 2.0) - 2.0).abs() <= 1e-9);
        }
        other => panic!("{other:?}"),
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        solve_for(
            &s,
            &x0,
            Resolution::DEFAULT,
            Prepare::Construct,
            Objective::LeastMotion,
            &mut Budget::unlimited(),
            &stop,
        ),
        Err(SolveError::Cancelled)
    );
}

/// Conflicting constraints are reported as before; refinement is not reached.
#[test]
fn conflicts_are_still_inconsistent() {
    let mut s = System::new();
    let [a, b, c] = [s.point(), s.point(), s.point()];
    let d = |a, b, distance| Constraint::Distance { a, b, distance };
    s.add(d(a, b, 1.0)).unwrap();
    s.add(d(b, c, 1.0)).unwrap();
    s.add(d(a, c, 3.0)).unwrap();
    let x0 = [0.0, 0.0, 1.0, 0.1, 2.0, 0.0];
    let r = solve_for(
        &s,
        &x0,
        Resolution::DEFAULT,
        Prepare::Construct,
        Objective::LeastMotion,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(matches!(r, Err(SolveError::Inconsistent { .. })));
}

/// A part past the dense limit keeps the solve's solution and says so.
#[test]
fn a_large_part_is_reported_unrefined() {
    let mut s = System::new();
    let first = s.point();
    let mut prev = first;
    let mut x0 = vec![0.0, 0.0];
    for i in 1..1002 {
        let q = s.point();
        s.add(Constraint::Horizontal { a: prev, b: q }).unwrap();
        x0.extend([f64::from(i), f64::from(i % 3)]);
        prev = q;
    }
    let least = run(&s, &x0, Prepare::Construct, Objective::LeastMotion);
    let plain = run(&s, &x0, Prepare::Construct, Objective::Feasible);
    assert_eq!(least.motion[0].end, MotionEnd::TooLarge);
    assert_eq!(least.motion[0].trials, 0);
    assert_eq!(least.values, plain.values);
}
