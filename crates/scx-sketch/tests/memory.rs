// Written for solidcorex. Apache-2.0.
//! `SK8` and `SK9` truths (research 79, SK8 and SK9 as built): a reference pose keeps each
//! construction's turn, a dragged free cluster moves rigidly, a distance inside the zone is a
//! coincidence, and two loci that touch fix their point.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_sketch::rank::analyze;
use scx_sketch::{
    Constraint, Objective, PointVar, Prepare, SolveError, Solved, StartError, System, solve_from,
};

fn from(s: &System, start: &[f64], reference: &[f64]) -> Result<Solved, SolveError> {
    solve_from(
        s,
        start,
        reference,
        Resolution::DEFAULT,
        Prepare::Construct,
        Objective::Feasible,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn put(x: &mut [f64], p: PointVar, v: (f64, f64)) {
    x[p.x.index()] = v.0;
    x[p.y.index()] = v.1;
}

fn at(x: &[f64], p: PointVar) -> (f64, f64) {
    (x[p.x.index()], x[p.y.index()])
}

fn dist(s: &mut System, a: PointVar, b: PointVar, d: f64) {
    s.add(Constraint::Distance { a, b, distance: d }).unwrap();
}

/// A fixed at the origin, B fixed at (10, 0), C 6 from A and 8 from B: C is (3.6, +-4.8).
fn triangle() -> (System, PointVar, PointVar, PointVar) {
    let mut s = System::new();
    let (a, b, c) = (s.fixed_point(), s.fixed_point(), s.point());
    dist(&mut s, a, c, 6.0);
    dist(&mut s, b, c, 8.0);
    (s, a, b, c)
}

#[test]
fn the_reference_turn_wins_over_the_start_side() {
    let (s, a, b, c) = triangle();
    let mut start = vec![0.0; s.len_vars()];
    put(&mut start, a, (0.0, 0.0));
    put(&mut start, b, (10.0, 0.0));
    put(&mut start, c, (3.0, -0.5));
    let mut reference = start.clone();
    put(&mut reference, c, (4.0, 3.0));
    let kept = from(&s, &start, &reference).unwrap();
    let got = at(&kept.values, c);
    assert!(
        (got.0 - 3.6).abs() < 1e-9 && (got.1 - 4.8).abs() < 1e-9,
        "{got:?}"
    );
    // Without a reference (the start is its own) the start's side is taken.
    let own = from(&s, &start, &start).unwrap();
    assert!(at(&own.values, c).1 < 0.0);
}

#[test]
fn a_dragged_free_cluster_moves_rigidly() {
    // A fixed, B and C free; AB 5, AC 5, BC 6: the cluster turns about A (one dof).
    let mut s = System::new();
    let (a, b, c) = (s.fixed_point(), s.point(), s.point());
    dist(&mut s, a, b, 5.0);
    dist(&mut s, a, c, 5.0);
    dist(&mut s, b, c, 6.0);
    let mut reference = vec![0.0; s.len_vars()];
    put(&mut reference, a, (0.0, 0.0));
    put(&mut reference, b, (3.0, 4.0));
    put(&mut reference, c, (-3.0, 4.0));
    let mut start = reference.clone();
    put(&mut start, a, (7.0, -2.0));
    let got = from(&s, &start, &reference).unwrap();
    assert_eq!(at(&got.values, b), (10.0, 2.0));
    assert_eq!(at(&got.values, c), (4.0, 2.0));
}

#[test]
fn a_distance_inside_the_zone_is_a_coincidence() {
    for fixed in [false, true] {
        let mut s = System::new();
        let a = s.fixed_point();
        let b = if fixed { s.fixed_point() } else { s.point() };
        dist(&mut s, a, b, 1e-12);
        let mut start = vec![0.0; s.len_vars()];
        put(&mut start, a, (1.0, 2.0));
        put(&mut start, b, (1.0, 2.0));
        let got = from(&s, &start, &start).unwrap();
        assert_eq!(at(&got.values, b), (1.0, 2.0));
        let r = analyze(
            &s,
            &got.values,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        // Coincident fixes both coordinates of a free point.
        assert_eq!(r.dof(), 0);
    }
}

#[test]
fn touching_circles_fix_their_point() {
    // C 5 from A (0, 0) and 5 from B (10, 0): the circles touch at (5, 0) only.
    let mut s = System::new();
    let (a, b, c) = (s.fixed_point(), s.fixed_point(), s.point());
    dist(&mut s, a, c, 5.0);
    dist(&mut s, b, c, 5.0);
    let mut x = vec![0.0; s.len_vars()];
    put(&mut x, b, (10.0, 0.0));
    put(&mut x, c, (5.0, 0.0));
    let r = analyze(
        &s,
        &x,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!((r.rank, r.dof()), (2, 0));
    // Crossing circles keep their first-order count: one rank short of nothing.
    let (s2, a2, b2, c2) = triangle();
    let mut y = vec![0.0; s2.len_vars()];
    put(&mut y, a2, (0.0, 0.0));
    put(&mut y, b2, (10.0, 0.0));
    put(&mut y, c2, (3.6, 4.8));
    let r2 = analyze(
        &s2,
        &y,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!((r2.rank, r2.dof()), (2, 0));
}

#[test]
fn a_bad_reference_is_refused() {
    let (s, ..) = triangle();
    let start = vec![0.0; s.len_vars()];
    let short = vec![0.0; s.len_vars() - 1];
    assert!(matches!(
        from(&s, &start, &short),
        Err(SolveError::Reference(StartError::Length { .. }))
    ));
    let mut nan = start.clone();
    nan[0] = f64::NAN;
    assert!(matches!(
        from(&s, &start, &nan),
        Err(SolveError::Reference(_))
    ));
}
