// Written for solidcorex. Apache-2.0.
//! Pin port truths (research 88, `PT26d`): the pin solver's `PatternPoint` with pattern
//! directions and `Smooth` (curvature continuity), against closed forms.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::Resolution;
use scx_sketch::rank::analyze;
use scx_sketch::{
    Constraint, PatternDirection, PointVar, SmoothEnd, SolveError, Solved, System, SystemError,
    solve,
};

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

fn pos(x: &[f64], p: PointVar) -> (f64, f64) {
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

/// `p` turned `angle` about `c`.
fn turned(p: (f64, f64), c: (f64, f64), angle: f64) -> (f64, f64) {
    let (dx, dy) = (p.0 - c.0, p.1 - c.1);
    let (s, k) = (sin(angle), cos(angle));
    (c.0 + dx * k - dy * s, c.1 + dx * s + dy * k)
}

/// A copy turned about the origin, moved by an offset and then 5 along and 2 across the
/// line from (0, 0) to (3, 4) (unit (0.6, 0.8), across it (-0.8, 0.6)), lies at the sum.
#[test]
fn a_copy_moves_along_and_across_a_direction_line() {
    let mut s = System::new();
    let p = s.fixed_point();
    let q = s.point();
    let [a, b] = [s.fixed_point(), s.fixed_point()];
    let (angle, offset) = (0.5, [0.3, -0.2]);
    for slot in 0..2 {
        let d = Some(PatternDirection {
            a,
            b,
            distance: [5.0, 2.0],
        });
        let directions = if slot == 0 { [d, None] } else { [None, d] };
        let mut s = s.clone();
        s.add(Constraint::PatternPoint {
            p,
            q,
            centre: None,
            angle,
            offset,
            directions,
        })
        .unwrap();
        let mut x = vec![0.0; s.len_vars()];
        put(&mut x, p, (1.0, 2.0));
        put(&mut x, b, (3.0, 4.0));
        put(&mut x, q, (7.0, -1.0));
        let out = run(&s, &x);
        let r = turned((1.0, 2.0), (0.0, 0.0), angle);
        let want = (
            r.0 + offset[0] + 5.0 * 0.6 + 2.0 * -0.8,
            r.1 + offset[1] + 5.0 * 0.8 + 2.0 * 0.6,
        );
        near(pos(&out.values, q), want);
        assert_eq!(dof(&s, &out.values), 0);
    }
}

/// Two directions about a centre add: the copy of (4, 1) a quarter turn about (1, 1), 2
/// along the x axis line and 3 across the line (0, 0) to (0, -1) (unit (0, -1), across it
/// (1, 0)), is (1, 4) + (2, 0) + (3, 0).
#[test]
fn two_directions_about_a_centre_add() {
    let mut s = System::new();
    let [p, c, a1, b1, a2, b2] = core::array::from_fn(|_| s.fixed_point());
    let q = s.point();
    s.add(Constraint::PatternPoint {
        p,
        q,
        centre: Some(c),
        angle: core::f64::consts::FRAC_PI_2,
        offset: [0.0, 0.0],
        directions: [
            Some(PatternDirection {
                a: a1,
                b: b1,
                distance: [2.0, 0.0],
            }),
            Some(PatternDirection {
                a: a2,
                b: b2,
                distance: [0.0, 3.0],
            }),
        ],
    })
    .unwrap();
    let mut x = vec![0.0; s.len_vars()];
    put(&mut x, p, (4.0, 1.0));
    put(&mut x, c, (1.0, 1.0));
    put(&mut x, b1, (7.0, 0.0));
    put(&mut x, b2, (0.0, -1.0));
    put(&mut x, q, (0.0, 0.0));
    let out = run(&s, &x);
    near(pos(&out.values, q), (6.0, 4.0));
    assert_eq!(dof(&s, &out.values), 0);
}

/// The pattern turns its direction line: the copy of a fixed (1, 2) held at (1, 4), 2
/// along a line from (0, 0) of length 3, puts the line's end at (0, 3).
#[test]
fn a_held_copy_turns_its_direction_line() {
    let mut s = System::new();
    let [p, q, a] = [s.fixed_point(), s.fixed_point(), s.fixed_point()];
    let b = s.point();
    s.add(Constraint::Distance {
        a,
        b,
        distance: 3.0,
    })
    .unwrap();
    s.add(Constraint::PatternPoint {
        p,
        q,
        centre: None,
        angle: 0.0,
        offset: [0.0, 0.0],
        directions: [
            Some(PatternDirection {
                a,
                b,
                distance: [2.0, 0.0],
            }),
            None,
        ],
    })
    .unwrap();
    let mut x = vec![0.0; s.len_vars()];
    put(&mut x, p, (1.0, 2.0));
    put(&mut x, q, (1.0, 4.0));
    put(&mut x, b, (0.5, 2.8));
    let out = run(&s, &x);
    near(pos(&out.values, b), (0.0, 3.0));
    assert_eq!(dof(&s, &out.values), 0);
}

/// A direction line of no length has no direction: the solve refuses it; a distance that is
/// not finite is refused when added.
#[test]
fn a_direction_line_of_no_length_and_bad_distances_are_refused() {
    let mut s = System::new();
    let [p, a, b] = [s.fixed_point(), s.fixed_point(), s.fixed_point()];
    let q = s.point();
    let mut bad = s.clone();
    for distance in [[f64::NAN, 0.0], [0.0, f64::INFINITY]] {
        assert!(matches!(
            bad.add(Constraint::PatternPoint {
                p,
                q,
                centre: None,
                angle: 0.0,
                offset: [0.0, 0.0],
                directions: [None, Some(PatternDirection { a, b, distance })],
            }),
            Err(SystemError::BadDistance { .. })
        ));
    }
    assert!(bad.constraints().is_empty());
    s.add(Constraint::PatternPoint {
        p,
        q,
        centre: None,
        angle: 0.0,
        offset: [0.0, 0.0],
        directions: [
            Some(PatternDirection {
                a,
                b,
                distance: [1.0, 0.0],
            }),
            None,
        ],
    })
    .unwrap();
    let mut x = vec![0.0; s.len_vars()];
    put(&mut x, a, (2.0, 2.0));
    put(&mut x, b, (2.0, 2.0));
    assert!(try_run(&s, &x).is_err());
}

/// Two lines meeting smoothly are parallel: a line from the fixed (1, 0) 2 long, smooth
/// with the fixed line (0, 0) to (1, 0), ends at (3, 0).
#[test]
fn lines_meeting_smoothly_run_on() {
    let mut s = System::new();
    let [o, at] = [s.fixed_point(), s.fixed_point()];
    let q = s.point();
    s.add(Constraint::Distance {
        a: at,
        b: q,
        distance: 2.0,
    })
    .unwrap();
    s.add(Constraint::Smooth {
        at,
        a: SmoothEnd::Line { a: o, b: at },
        b: SmoothEnd::Line { a: at, b: q },
    })
    .unwrap();
    let mut x = vec![0.0; s.len_vars()];
    put(&mut x, at, (1.0, 0.0));
    put(&mut x, q, (2.8, 0.5));
    let out = run(&s, &x);
    near(pos(&out.values, q), (3.0, 0.0));
    assert_eq!(dof(&s, &out.values), 0);
}

/// An arc meeting a circle smoothly (same tangent, same curvature) at a point of it is on
/// the same circle: the arc starting at the fixed (0, 2) on the circle of radius 2 about
/// (0, 0) has its centre at (0, 0), both ways round.
#[test]
fn arcs_meeting_smoothly_share_their_circle() {
    for flip in [false, true] {
        let mut s = System::new();
        let [c, rim, at] = [s.fixed_point(), s.fixed_point(), s.fixed_point()];
        let d = s.point();
        let one = SmoothEnd::Arc { centre: c, rim };
        let two = SmoothEnd::Arc { centre: d, rim: at };
        let (a, b) = if flip { (two, one) } else { (one, two) };
        s.add(Constraint::Smooth { at, a, b }).unwrap();
        let mut x = vec![0.0; s.len_vars()];
        put(&mut x, rim, (2.0, 0.0));
        put(&mut x, at, (0.0, 2.0));
        put(&mut x, d, (0.3, -0.4));
        let out = run(&s, &x);
        near(pos(&out.values, d), (0.0, 0.0));
        assert_eq!(dof(&s, &out.values), 0, "{flip}");
    }
}

/// A line has no curvature, so no arc meets it smoothly: the solve finds no answer (the
/// pin's least squares lands somewhere between).
#[test]
fn a_line_and_an_arc_cannot_meet_smoothly() {
    let mut s = System::new();
    let [o, at] = [s.fixed_point(), s.fixed_point()];
    let c = s.point();
    s.add(Constraint::Smooth {
        at,
        a: SmoothEnd::Line { a: o, b: at },
        b: SmoothEnd::Arc { centre: c, rim: at },
    })
    .unwrap();
    let mut x = vec![0.0; s.len_vars()];
    put(&mut x, at, (1.0, 0.0));
    put(&mut x, c, (1.0, 3.0));
    assert!(try_run(&s, &x).is_err());
}

/// A meeting point that is not an end of a line, or is an arc's centre, is refused.
#[test]
fn a_smooth_point_off_the_ends_is_refused() {
    let mut s = System::new();
    let [p, a, b, c] = [s.point(), s.point(), s.point(), s.point()];
    let line = SmoothEnd::Line { a, b };
    let arc = SmoothEnd::Arc { centre: c, rim: a };
    for (at, x, y) in [
        (p, line, arc),
        (a, line, SmoothEnd::Arc { centre: a, rim: b }),
    ] {
        assert_eq!(
            s.add(Constraint::Smooth { at, a: x, b: y }),
            Err(SystemError::NotAnEnd)
        );
    }
    assert!(s.constraints().is_empty());
}
