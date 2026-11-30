// Written for solidcorex. Apache-2.0.
//! Rank and redundancy truths (research 79 SK4): a square with one redundant distance names
//! that row, a free point has two degrees of freedom, the 1-1-3 triangle conflicts, the gap is
//! certified or absent, and the walk is deterministic.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_sketch::rank::{Analysis, RankError, analyze};
use scx_sketch::{Constraint, ConstraintId, PointVar, SolveError, Stationarity, System, solve};

fn run(s: &System, x: &[f64]) -> Analysis {
    analyze(
        s,
        x,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn ids(v: &[scx_sketch::rank::Redundancy]) -> Vec<usize> {
    v.iter().map(|r| r.constraint.index()).collect()
}

/// A fixed at the origin; B, C, D free; AB = 1 level, BC = 1 plumb, CD level, DA plumb: the
/// unit square, six rows for six unknowns. Returns the system, the square and the ids.
fn square() -> (System, Vec<f64>, [ConstraintId; 6], [PointVar; 4]) {
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.point();
    let c = s.point();
    let d = s.point();
    let mut add = |k| s.add(k).unwrap();
    let i0 = add(Constraint::Horizontal { a, b });
    let i1 = add(Constraint::Distance {
        a,
        b,
        distance: 1.0,
    });
    let i2 = add(Constraint::Vertical { a: b, b: c });
    let i3 = add(Constraint::Distance {
        a: b,
        b: c,
        distance: 1.0,
    });
    let i4 = add(Constraint::Horizontal { a: c, b: d });
    let i5 = add(Constraint::Vertical { a: d, b: a });
    (
        s,
        vec![0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0],
        [i0, i1, i2, i3, i4, i5],
        [a, b, c, d],
    )
}

#[test]
fn square_is_rigid() {
    let (s, x, _, _) = square();
    let a = run(&s, &x);
    assert_eq!((a.unknowns, a.rows, a.rank, a.dof()), (6, 6, 6, 0));
    assert!(a.certified());
    assert!(a.redundant.is_empty() && a.conflicting.is_empty());
}

#[test]
fn square_with_a_redundant_distance_names_that_row() {
    let (mut s, x, ids6, [_, _, c, d]) = square();
    // CD = 1: already implied by the rest.
    let extra = s
        .add(Constraint::Distance {
            a: c,
            b: d,
            distance: 1.0,
        })
        .unwrap();
    let a = run(&s, &x);
    assert_eq!((a.rows, a.rank, a.dof()), (7, 6, 0));
    assert!(a.certified());
    assert_eq!(ids(&a.redundant), vec![extra.index()]);
    assert!(a.conflicting.is_empty());
    // The rows that imply it are named, all earlier, among the six.
    let by = &a.redundant[0].by;
    assert!(!by.is_empty() && by.iter().all(|b| ids6.contains(b)));
    // The redundant row is the same at the solved values from a rough start.
    let rough = [0.0, 0.0, 0.8, 0.3, 1.3, 0.7, 0.2, 1.2];
    let solved = solve(
        &s,
        &rough,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(ids(&run(&s, &solved.values).redundant), vec![extra.index()]);
}

#[test]
fn square_with_a_wrong_distance_is_a_conflict() {
    let (mut s, x, _, [_, _, c, d]) = square();
    let extra = s
        .add(Constraint::Distance {
            a: c,
            b: d,
            distance: 1.5,
        })
        .unwrap();
    let a = run(&s, &x);
    assert_eq!(ids(&a.conflicting), vec![extra.index()]);
    assert!(a.redundant.is_empty());
}

#[test]
fn a_free_point_has_two_degrees_of_freedom() {
    let mut s = System::new();
    let _p = s.point();
    let a = run(&s, &[3.0, 4.0]);
    assert_eq!((a.unknowns, a.rows, a.rank, a.dof()), (2, 0, 0, 2));
    assert!(a.certified());
    // One level constraint to a fixed point leaves one.
    let mut s = System::new();
    let f = s.fixed_point();
    let p = s.point();
    s.add(Constraint::Horizontal { a: f, b: p }).unwrap();
    let a = run(&s, &[0.0, 0.0, 3.0, 0.0]);
    assert_eq!((a.rank, a.dof()), (1, 1));
}

/// A, B, C free with AB = 1, BC = 1, AC = 3: collinear least-squares point.
fn triangle_113() -> (System, Vec<f64>) {
    let mut s = System::new();
    let a = s.point();
    let b = s.point();
    let c = s.point();
    s.add(Constraint::Distance {
        a,
        b,
        distance: 1.0,
    })
    .unwrap();
    s.add(Constraint::Distance {
        a: b,
        b: c,
        distance: 1.0,
    })
    .unwrap();
    s.add(Constraint::Distance {
        a,
        b: c,
        distance: 3.0,
    })
    .unwrap();
    (s, vec![0.0, 0.0, 1.2, 0.4, 2.5, 0.0])
}

#[test]
fn the_1_1_3_triangle_conflicts() {
    let (s, start) = triangle_113();
    let err = solve(
        &s,
        &start,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_err();
    let SolveError::Inconsistent {
        best, stationarity, ..
    } = err
    else {
        panic!("{err:?}")
    };
    assert_eq!(stationarity, Stationarity::Dependent);
    let a = run(&s, &best);
    assert!(a.certified());
    // Collinear: the three distance rows are dependent (rank 2 of 3), the last one named,
    // with the two rows it combines.
    assert_eq!((a.rows, a.rank), (3, 2));
    assert_eq!(ids(&a.conflicting), vec![2]);
    let by: Vec<usize> = a.conflicting[0].by.iter().map(|c| c.index()).collect();
    assert_eq!(by, vec![0, 1]);
    assert!(a.redundant.is_empty());
}

/// A rank cannot tell a conflict from a saddle: P between fixed A and B with both distances
/// 3 has dependent rows and unmet residuals, yet the system is feasible off the axis.
#[test]
fn rank_cannot_tell_a_saddle_of_a_feasible_system_from_a_conflict() {
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.fixed_point();
    let p = s.point();
    s.add(Constraint::Distance {
        a,
        b: p,
        distance: 3.0,
    })
    .unwrap();
    s.add(Constraint::Distance {
        a: b,
        b: p,
        distance: 3.0,
    })
    .unwrap();
    let start = [0.0, 0.0, 4.0, 0.0, 2.0, 0.0];
    let err = solve(
        &s,
        &start,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(
        err,
        SolveError::Inconsistent {
            stationarity: Stationarity::Dependent,
            ..
        }
    ));
    // Off the axis the same system solves.
    let ok = solve(
        &s,
        &[0.0, 0.0, 4.0, 0.0, 2.0, 1.0],
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!((ok.values[5].abs() - 5.0_f64.sqrt()).abs() < 1e-9);
}

/// The gap is certified or absent: two distance rows from P to A and to B, B a hair off the
/// line through A and P, have singular values `sqrt 2` and about the hair. Whenever a gap is
/// given the rank is the right one for the hair's size, and some hairs have none.
#[test]
fn the_gap_is_certified_or_absent() {
    let mut saw_none = false;
    let mut hair = 1e-9;
    while hair < 1e-1 {
        let mut s = System::new();
        let a = s.fixed_point();
        let b = s.fixed_point();
        let p = s.point();
        s.add(Constraint::Distance {
            a,
            b: p,
            distance: 1.0,
        })
        .unwrap();
        s.add(Constraint::Distance {
            a: b,
            b: p,
            distance: 1.0,
        })
        .unwrap();
        // A = (-1, 0), B = (1, h), P = (0, 0): unit rows nearly opposite.
        let x = [-1.0, 0.0, 1.0, hair, 0.0, 0.0];
        let an = run(&s, &x);
        match an.gap {
            Some(g) => {
                assert!(g.above > g.below);
                // The second singular value is about hair/2 * ... >= hair/4; the bound must
                // not contradict it.
                if hair <= 1e-8 {
                    assert_eq!(an.rank, 1, "hair {hair}");
                }
                if hair >= 1e-2 {
                    assert_eq!(an.rank, 2, "hair {hair}");
                }
            }
            None => saw_none = true,
        }
        hair *= 1.5;
    }
    assert!(saw_none, "no hair fell inside the uncertain band");
}

#[test]
fn analysis_is_deterministic_and_budgeted() {
    let (s, x, _, _) = square();
    assert_eq!(run(&s, &x), run(&s, &x));
    let err = analyze(
        &s,
        &x,
        Resolution::DEFAULT,
        &mut Budget::new(5),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(err, RankError::Exhausted { .. }));
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        analyze(&s, &x, Resolution::DEFAULT, &mut Budget::unlimited(), &stop).unwrap_err(),
        RankError::Cancelled
    );
    assert!(matches!(
        analyze(
            &s,
            &x[..3],
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(RankError::Start(_))
    ));
}

#[test]
fn a_constraint_on_fixed_points_only_is_redundant_or_conflicting() {
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.fixed_point();
    let ok = s
        .add(Constraint::Distance {
            a,
            b,
            distance: 5.0,
        })
        .unwrap();
    let bad = s
        .add(Constraint::Distance {
            a,
            b,
            distance: 6.0,
        })
        .unwrap();
    let an = run(&s, &[0.0, 0.0, 3.0, 4.0]);
    assert_eq!(ids(&an.redundant), vec![ok.index()]);
    assert_eq!(ids(&an.conflicting), vec![bad.index()]);
    assert_eq!(an.dof(), 0);
}

/// A component too large for the singular values gets the row walk's rank and no gap.
#[test]
fn a_large_component_has_a_rank_but_no_gap() {
    let n = 160;
    let mut s = System::new();
    let f = s.fixed_point();
    let p: Vec<_> = (0..n).map(|_| s.point()).collect();
    let mut x = vec![0.0, 0.0];
    let mut prev = f;
    for (i, q) in p.iter().enumerate() {
        s.add(Constraint::Distance {
            a: prev,
            b: *q,
            distance: 1.0,
        })
        .unwrap();
        s.add(Constraint::Horizontal { a: prev, b: *q }).unwrap();
        x.extend([(i + 1) as f64, 0.0]);
        prev = *q;
    }
    let a = run(&s, &x);
    assert_eq!((a.unknowns, a.rows, a.rank), (2 * n, 2 * n, 2 * n));
    assert!(!a.certified() && a.redundant.is_empty());
}
