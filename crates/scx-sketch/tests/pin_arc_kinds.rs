// Written for solidcorex. Apache-2.0.
//! Pin port truths (research 88, PT26d): the pin solver's `ArcLengthDimension` and
//! `PointAlong` on an arc, against closed forms.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::Resolution;
use scx_sketch::rank::analyze;
use scx_sketch::{Constraint, PointVar, SolveError, Solved, System, SystemError, solve};

const TOL: f64 = 1e-9;

fn try_run(system: &System, start: &[f64]) -> Result<Solved, SolveError> {
    solve(
        system,
        start,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn run(system: &System, start: &[f64]) -> Solved {
    try_run(system, start).unwrap()
}

fn dof(system: &System, x: &[f64]) -> usize {
    analyze(
        system,
        x,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .dof()
}

fn at(x: &[f64], p: PointVar) -> (f64, f64) {
    (x[p.x.index()], x[p.y.index()])
}

fn near(got: (f64, f64), want: (f64, f64)) {
    assert!(
        (got.0 - want.0).abs() <= TOL && (got.1 - want.1).abs() <= TOL,
        "{got:?} vs {want:?}"
    );
}

fn put(x: &mut [f64], p: PointVar, v: (f64, f64)) {
    x[p.x.index()] = v.0;
    x[p.y.index()] = v.1;
}

/// An arc about a fixed (0, 0) from a fixed (3, 0), its end 3 from the centre, `length`
/// long ends at the turn `length / 3` counter-clockwise: in each quadrant, past a half turn
/// and nearly a full one.
#[test]
fn an_arc_length_turns_the_end_by_length_over_radius() {
    for turn in [0.1, FRAC_PI_2 + 0.4, 2.5, PI + 0.7, 5.5, TAU - 0.05] {
        let mut s = System::new();
        let c = s.fixed_point();
        let a = s.fixed_point();
        let b = s.point();
        s.add(Constraint::Distance {
            a: c,
            b,
            distance: 3.0,
        })
        .unwrap();
        s.add(Constraint::ArcLength {
            centre: c,
            start: a,
            end: b,
            length: 3.0 * turn,
        })
        .unwrap();
        let mut x = vec![0.0; s.len_vars()];
        put(&mut x, a, (3.0, 0.0));
        // Start a little short of the end, on the same turn.
        let t0 = turn - 0.03;
        put(&mut x, b, (2.8 * cos(t0), 2.8 * sin(t0)));
        let out = run(&s, &x);
        near(at(&out.values, b), (3.0 * cos(turn), 3.0 * sin(turn)));
        assert_eq!(dof(&s, &out.values), 0, "{turn}");
    }
}

/// The radius is the start's: an arc a quarter turn about (0, 0) to the fixed (0, 5), its
/// start on the positive x axis, `3 pi` long starts at (6, 0) (radius `3 pi / (pi / 2)`).
#[test]
fn an_arc_length_sets_the_start_radius_for_a_fixed_turn() {
    let mut s = System::new();
    let c = s.fixed_point();
    let a = s.point();
    let b = s.fixed_point();
    s.add(Constraint::Horizontal { a: c, b: a }).unwrap();
    s.add(Constraint::ArcLength {
        centre: c,
        start: a,
        end: b,
        length: 3.0 * PI,
    })
    .unwrap();
    let mut x = vec![0.0; s.len_vars()];
    put(&mut x, b, (0.0, 5.0));
    put(&mut x, a, (4.0, 0.3));
    let out = run(&s, &x);
    near(at(&out.values, a), (6.0, 0.0));
    assert_eq!(dof(&s, &out.values), 0);
}

/// An end on the start's ray is a full turn (the pin's lift of no turn): an arc from (3, 0)
/// back to (3, 0) about (0, 0) is `6 pi` long, and a short length is inconsistent.
#[test]
fn an_end_on_the_start_ray_is_a_full_turn() {
    for (length, ok) in [(6.0 * PI, true), (1.0, false)] {
        let mut s = System::new();
        let c = s.fixed_point();
        let a = s.fixed_point();
        let b = s.fixed_point();
        let free = s.point();
        s.add(Constraint::ArcLength {
            centre: c,
            start: a,
            end: b,
            length,
        })
        .unwrap();
        s.add(Constraint::Coincident { a: c, b: free }).unwrap();
        let mut x = vec![0.0; s.len_vars()];
        put(&mut x, a, (3.0, 0.0));
        put(&mut x, b, (3.0, 0.0));
        put(&mut x, free, (1.0, 1.0));
        let out = try_run(&s, &x);
        assert_eq!(out.is_ok(), ok, "{length}: {out:?}");
    }
}

/// A point the share `t` along the arc about (1, 1) from (4, 1) counter-clockwise to
/// (1, -2), three quarters of a turn, is at the turn `t 3 pi / 2`: the ends at 0 and 1, the
/// top at a third.
#[test]
fn a_point_along_an_arc_is_the_share_of_its_turn() {
    for t in [0.0, 1.0 / 3.0, 0.5, 0.9, 1.0] {
        let mut s = System::new();
        let c = s.fixed_point();
        let a = s.fixed_point();
        let b = s.fixed_point();
        let p = s.point();
        s.add(Constraint::PointAlongArc {
            p,
            centre: c,
            start: a,
            end: b,
            t,
        })
        .unwrap();
        let mut x = vec![0.0; s.len_vars()];
        put(&mut x, c, (1.0, 1.0));
        put(&mut x, a, (4.0, 1.0));
        put(&mut x, b, (1.0, -2.0));
        put(&mut x, p, (-3.0, 6.0));
        let out = run(&s, &x);
        let turn = t * 1.5 * PI;
        near(
            at(&out.values, p),
            (1.0 + 3.0 * cos(turn), 1.0 + 3.0 * sin(turn)),
        );
        assert_eq!(dof(&s, &out.values), 0, "{t}");
    }
}

/// A point held halfway along an arc whose end is free on a fixed radius moves the end:
/// the point fixed at the top of a circle of radius 2 about (0, 0), the start at (2, 0),
/// halfway along puts the end at (-2, 0).
#[test]
fn a_point_along_an_arc_moves_the_arc() {
    let mut s = System::new();
    let c = s.fixed_point();
    let a = s.fixed_point();
    let b = s.point();
    let p = s.fixed_point();
    s.add(Constraint::Distance {
        a: c,
        b,
        distance: 2.0,
    })
    .unwrap();
    s.add(Constraint::PointAlongArc {
        p,
        centre: c,
        start: a,
        end: b,
        t: 0.5,
    })
    .unwrap();
    let mut x = vec![0.0; s.len_vars()];
    put(&mut x, a, (2.0, 0.0));
    put(&mut x, p, (0.0, 2.0));
    put(&mut x, b, (-1.9, 0.4));
    let out = run(&s, &x);
    near(at(&out.values, b), (-2.0, 0.0));
}

/// A negative or non-finite length, a share outside 0 to 1 and the arc's own point held
/// along it are refused when added (the pin's refusals, sketch model.rs).
#[test]
fn bad_arc_values_are_refused() {
    let mut s = System::new();
    let [p, c, a, b] = [s.point(), s.point(), s.point(), s.point()];
    for length in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            s.add(Constraint::ArcLength {
                centre: c,
                start: a,
                end: b,
                length
            }),
            Err(SystemError::BadDistance { .. })
        ));
    }
    for t in [-0.1, 1.5, f64::NAN] {
        assert!(matches!(
            s.add(Constraint::PointAlongArc {
                p,
                centre: c,
                start: a,
                end: b,
                t
            }),
            Err(SystemError::BadFraction { .. })
        ));
    }
    for own in [c, a, b] {
        assert_eq!(
            s.add(Constraint::PointAlongArc {
                p: own,
                centre: c,
                start: a,
                end: b,
                t: 0.5
            }),
            Err(SystemError::OwnPoint)
        );
    }
    assert!(s.constraints().is_empty());
}
