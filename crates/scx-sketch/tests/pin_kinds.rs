// Written for solidcorex. Apache-2.0.
//! Pin port truths (research 88, part 4 of the PT26 brief): the pin solver's `LineAngle`,
//! `ArcSweep`, `SlotOverallLength`, `PatternPoint` and `PointAlong` kinds, against closed
//! forms.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, sin};
use scx_num::units::Resolution;
use scx_sketch::rank::analyze;
use scx_sketch::{CircleVar, Constraint, PointVar, Solved, System, SystemError, solve};

const TOL: f64 = 1e-9;

fn run(system: &System, start: &[f64]) -> Solved {
    solve(
        system,
        start,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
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

/// A line from a fixed (1, 1), 4 long, held at an angle from the x axis ends at
/// `(1 + 4 cos a, 1 + 4 sin a)`, for angles in each quadrant and one past a half turn; the
/// angle alone leaves the length free (dof 1).
#[test]
fn a_line_angle_turns_the_line_from_the_x_axis() {
    for angle in [FRAC_PI_6, 2.5, -2.0, -FRAC_PI_3, PI + 0.3] {
        let mut s = System::new();
        let a = s.fixed_point();
        let b = s.point();
        s.add(Constraint::LineAngle { a, b, angle }).unwrap();
        let mut x = vec![0.0; s.len_vars()];
        put(&mut x, a, (1.0, 1.0));
        // Start a little off the ray, on its side of the pole.
        put(
            &mut x,
            b,
            (1.0 + 3.0 * cos(angle + 0.2), 1.0 + 3.0 * sin(angle + 0.2)),
        );
        assert_eq!(dof(&s, &x), 1, "{angle}");
        s.add(Constraint::Distance {
            a,
            b,
            distance: 4.0,
        })
        .unwrap();
        let out = run(&s, &x);
        near(
            at(&out.values, b),
            (1.0 + 4.0 * cos(angle), 1.0 + 4.0 * sin(angle)),
        );
        assert_eq!(dof(&s, &out.values), 0, "{angle}");
    }
}

/// A line angle alone turns a free line rather than shortening it: from 3 long at 0.2 off,
/// the line ends on the ray still near 3 long (the pin scales its row by the line's
/// original length for the same reason).
#[test]
fn a_line_angle_alone_turns_rather_than_collapses() {
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.point();
    s.add(Constraint::LineAngle { a, b, angle: 1.0 }).unwrap();
    let mut x = vec![0.0; s.len_vars()];
    put(&mut x, b, (3.0 * cos(1.2), 3.0 * sin(1.2)));
    let out = run(&s, &x);
    let (bx, by) = at(&out.values, b);
    let l = hypot(bx, by);
    assert!(l > 2.9 && l < 3.1, "{l}");
    near((bx / l, by / l), (cos(1.0), sin(1.0)));
}

/// An arc about the origin from (2, 0), its end held 2 from the centre: a sweep of `s`
/// puts the end at `(2 cos s, 2 sin s)`, counter-clockwise for a positive sweep and
/// clockwise for a negative one (3 pi / 2 and -pi / 2 meet the same end).
#[test]
fn an_arc_sweep_places_the_end() {
    for sweep in [FRAC_PI_3, 3.0 * FRAC_PI_2, -FRAC_PI_2, 2.9] {
        let mut s = System::new();
        let centre = s.fixed_point();
        let start = s.fixed_point();
        let end = s.point();
        s.add(Constraint::ArcSweep {
            centre,
            start,
            end,
            sweep,
        })
        .unwrap();
        s.add(Constraint::Distance {
            a: centre,
            b: end,
            distance: 2.0,
        })
        .unwrap();
        let mut x = vec![0.0; s.len_vars()];
        put(&mut x, start, (2.0, 0.0));
        put(
            &mut x,
            end,
            (1.8 * cos(sweep - 0.25), 1.8 * sin(sweep - 0.25)),
        );
        let out = run(&s, &x);
        near(at(&out.values, end), (2.0 * cos(sweep), 2.0 * sin(sweep)));
        assert_eq!(dof(&s, &out.values), 0, "{sweep}");
    }
}

/// A horizontal slot whose first end round sits at the origin with radius 1 and whose second
/// has radius 1.5: 10 overall puts the second centre at `10 - 1 - 1.5 = 7.5`. One centre for
/// both rounds leaves the radii's row alone: radius 1 fixed, the other is `length - 1`.
#[test]
fn a_slot_overall_length_spaces_the_end_rounds() {
    let mut s = System::new();
    let a = CircleVar {
        centre: s.fixed_point(),
        radius: s.fixed_var(),
    };
    let b = CircleVar {
        centre: s.point(),
        radius: s.fixed_var(),
    };
    s.add(Constraint::Horizontal {
        a: a.centre,
        b: b.centre,
    })
    .unwrap();
    s.add(Constraint::SlotLength { a, b, length: 10.0 })
        .unwrap();
    let mut x = vec![0.0; s.len_vars()];
    x[a.radius.index()] = 1.0;
    x[b.radius.index()] = 1.5;
    put(&mut x, b.centre, (4.0, 0.7));
    let out = run(&s, &x);
    near(at(&out.values, b.centre), (7.5, 0.0));
    assert_eq!(dof(&s, &out.values), 0);

    let mut s = System::new();
    let centre = s.fixed_point();
    let a = CircleVar {
        centre,
        radius: s.fixed_var(),
    };
    let b = CircleVar {
        centre,
        radius: s.var(),
    };
    s.add(Constraint::SlotLength { a, b, length: 4.0 }).unwrap();
    let mut x = vec![0.0; s.len_vars()];
    x[a.radius.index()] = 1.0;
    x[b.radius.index()] = 2.0;
    let out = run(&s, &x);
    assert!((out.values[b.radius.index()] - 3.0).abs() <= TOL);
}

/// A pattern copy of (3, 1) turned a quarter about (1, 1) and moved (0.5, 0) is
/// (1.5, 3); about the origin, (2, 0) turned a half and moved (0, 1) is (-2, 1).
#[test]
fn a_pattern_point_is_the_turned_and_moved_source() {
    for (centre, src, angle, offset, want) in [
        (
            Some((1.0, 1.0)),
            (3.0, 1.0),
            FRAC_PI_2,
            [0.5, 0.0],
            (1.5, 3.0),
        ),
        (None, (2.0, 0.0), PI, [0.0, 1.0], (-2.0, 1.0)),
    ] {
        let mut s = System::new();
        let p = s.fixed_point();
        let q = s.point();
        let c = centre.map(|_| s.fixed_point());
        s.add(Constraint::PatternPoint {
            p,
            q,
            centre: c,
            angle,
            offset,
            directions: [None, None],
        })
        .unwrap();
        let mut x = vec![0.0; s.len_vars()];
        put(&mut x, p, src);
        if let (Some(c), Some(v)) = (c, centre) {
            put(&mut x, c, v);
        }
        put(&mut x, q, (7.0, -3.0));
        let out = run(&s, &x);
        near(at(&out.values, q), want);
        assert_eq!(dof(&s, &out.values), 0);
    }
}

/// A point a quarter of the way from (0, 0) to (4, 2) is (1, 0.5); at the ends it is the
/// end.
#[test]
fn a_point_along_a_line_is_the_fraction_of_the_way() {
    for (t, want) in [(0.25, (1.0, 0.5)), (1.0, (4.0, 2.0)), (0.0, (0.0, 0.0))] {
        let mut s = System::new();
        let a = s.fixed_point();
        let b = s.fixed_point();
        let p = s.point();
        s.add(Constraint::PointAlong { p, a, b, t }).unwrap();
        let mut x = vec![0.0; s.len_vars()];
        put(&mut x, b, (4.0, 2.0));
        put(&mut x, p, (-1.0, 5.0));
        let out = run(&s, &x);
        near(at(&out.values, p), want);
        assert_eq!(dof(&s, &out.values), 0);
    }
}

/// Values that are not finite, a negative overall length, a sweep of no turn or a full turn,
/// a fraction outside 0 to 1 and a line's own end held along it are refused when added (the
/// pin's refusals, sketch model.rs).
#[test]
fn bad_values_are_refused() {
    let mut s = System::new();
    let [a, b, c] = [s.point(), s.point(), s.point()];
    let ca = s.circle();
    let cb = s.circle();
    assert!(matches!(
        s.add(Constraint::LineAngle {
            a,
            b,
            angle: f64::NAN
        }),
        Err(SystemError::BadAngle { .. })
    ));
    assert!(matches!(
        s.add(Constraint::ArcSweep {
            centre: a,
            start: b,
            end: c,
            sweep: f64::INFINITY
        }),
        Err(SystemError::BadSweep { .. })
    ));
    for sweep in [0.0, -1e-10, TAU, -TAU, 7.0] {
        assert_eq!(
            s.add(Constraint::ArcSweep {
                centre: a,
                start: b,
                end: c,
                sweep
            }),
            Err(SystemError::BadSweep { sweep })
        );
    }
    assert!(matches!(
        s.add(Constraint::SlotLength {
            a: ca,
            b: cb,
            length: -1.0
        }),
        Err(SystemError::BadDistance { distance: -1.0 })
    ));
    assert!(matches!(
        s.add(Constraint::PatternPoint {
            p: a,
            q: b,
            centre: None,
            angle: 0.0,
            offset: [0.0, f64::NAN],
            directions: [None, None],
        }),
        Err(SystemError::BadDistance { .. })
    ));
    assert!(matches!(
        s.add(Constraint::PointAlong {
            p: a,
            a: b,
            b: c,
            t: f64::NAN
        }),
        Err(SystemError::BadFraction { .. })
    ));
    for t in [-0.1, 1.5] {
        assert_eq!(
            s.add(Constraint::PointAlong {
                p: a,
                a: b,
                b: c,
                t
            }),
            Err(SystemError::BadFraction { t })
        );
    }
    assert_eq!(
        s.add(Constraint::PointAlong {
            p: a,
            a: b,
            b: a,
            t: 0.5
        }),
        Err(SystemError::OwnPoint)
    );
    assert!(s.constraints().is_empty());
}
