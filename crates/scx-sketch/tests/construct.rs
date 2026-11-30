// Written for solidcorex. Apache-2.0.
//! `SK3b` truths (research 79 §34): construction and elimination ahead of LM.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_sketch::{
    Constraint, PointVar, Prepare, SolveError, Solved, System, SystemError, solve, solve_with,
};

fn run(system: &System, start: &[f64]) -> Result<Solved, SolveError> {
    solve(
        system,
        start,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn at(x: &[f64], p: PointVar) -> (f64, f64) {
    (x[p.x.index()], x[p.y.index()])
}

fn near(got: (f64, f64), want: (f64, f64)) {
    assert!(
        (got.0 - want.0).abs() < 1e-12 && (got.1 - want.1).abs() < 1e-12,
        "{got:?} vs {want:?}"
    );
}

/// A sketch every point of which is constructed: A fixed at the origin; B 6 to its right on
/// its level (an offset and a horizontal); C 5 from both; M the midpoint of AC; D on line BC
/// below M's vertical; E the mirror image of C across AB; F on the circle ABC, 7/8 above A.
fn mixed() -> (System, [PointVar; 7]) {
    let mut s = System::new();
    let a = s.fixed_point();
    let [b, c, m, d, e, f] = [
        s.point(),
        s.point(),
        s.point(),
        s.point(),
        s.point(),
        s.point(),
    ];
    for k in [
        Constraint::HorizontalDistance {
            a,
            b,
            distance: 6.0,
        },
        Constraint::Horizontal { a, b },
        Constraint::Distance {
            a,
            b: c,
            distance: 5.0,
        },
        Constraint::Distance {
            a: b,
            b: c,
            distance: 5.0,
        },
        Constraint::Midpoint { m, a, b: c },
        Constraint::PointOnLine { p: d, a: b, b: c },
        Constraint::Vertical { a: d, b: m },
        Constraint::Symmetric { p: c, q: e, a, b },
        Constraint::PointOnCircle { p: f, a, b, c },
        Constraint::VerticalDistance {
            a,
            b: f,
            distance: 0.875,
        },
    ] {
        s.add(k).unwrap();
    }
    (s, [a, b, c, m, d, e, f])
}

fn mixed_start(c: (f64, f64)) -> Vec<f64> {
    vec![
        0.0, 0.0, 5.0, 1.0, c.0, c.1, 1.0, 1.0, 2.0, 5.0, 2.0, -2.0, 5.0, 1.0,
    ]
}

#[test]
fn a_fully_constructive_sketch_needs_no_lm_iteration() {
    let (s, [_, b, c, m, d, e, f]) = mixed();
    let out = run(&s, &mixed_start((2.5, 3.0))).unwrap();
    // Zero LM iterations: no component reaches LM at all.
    assert!(out.components.is_empty(), "{:?}", out.components);
    assert_eq!(out.construction.unknowns, 0);
    // C, M, D, E and F placed; B by its classes; four rows eliminated by classes.
    assert_eq!(out.construction.placed, 5);
    assert_eq!(out.construction.eliminated, 4);
    // The closed forms: two circles of radius 5 six apart meet at (3, ±4); the circle ABC
    // has centre (3, 7/8) and radius 25/8, so the line y = 7/8 meets it at x = 3 ± 25/8.
    assert_eq!(at(&out.values, b), (6.0, 0.0));
    assert_eq!(at(&out.values, c), (3.0, 4.0));
    near(at(&out.values, m), (1.5, 2.0));
    near(at(&out.values, d), (1.5, 6.0));
    near(at(&out.values, e), (3.0, -4.0));
    near(at(&out.values, f), (6.125, 0.875));
    assert!(out.residual < 1e-12);
    assert!(out.bound.is_some());
}

#[test]
fn starts_on_one_branch_give_the_same_bits() {
    let (s, _) = mixed();
    let one = run(&s, &mixed_start((2.5, 3.0))).unwrap();
    let two = run(&s, &mixed_start((-7.0, 40.0))).unwrap();
    assert_eq!(one.values, two.values);
}

#[test]
fn a_start_across_the_bisector_takes_the_mirrored_branch() {
    let (s, [_, _, c, m, d, e, f]) = mixed();
    let out = run(&s, &mixed_start((2.5, -3.0))).unwrap();
    assert!(out.components.is_empty());
    assert_eq!(at(&out.values, c), (3.0, -4.0));
    near(at(&out.values, m), (1.5, -2.0));
    near(at(&out.values, d), (1.5, -6.0));
    near(at(&out.values, e), (3.0, 4.0));
    // F on the mirrored circle (centre (3, -7/8)), on the start's side: x = 3 + √429/8.
    near(at(&out.values, f), (3.0 + 429.0_f64.sqrt() / 8.0, 0.875));
}

#[test]
fn a_start_on_the_bisector_is_not_guessed() {
    // C starts on the line through the candidates' midpoint along AB, as near one branch as
    // the other: construction leaves C to LM rather than guess. LM, started on the mirror
    // line, stays on it (the y-derivatives vanish there) and reports the saddle as unmet.
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.fixed_point();
    let c = s.point();
    s.add(Constraint::Distance {
        a,
        b: c,
        distance: 5.0,
    })
    .unwrap();
    s.add(Constraint::Distance {
        a: b,
        b: c,
        distance: 5.0,
    })
    .unwrap();
    let err = run(&s, &[0.0, 0.0, 6.0, 0.0, 1.0, 0.0]).unwrap_err();
    let SolveError::Inconsistent { best, .. } = err else {
        panic!("{err:?}")
    };
    assert_eq!(best[c.y.index()], 0.0);
    // Off the line by any amount, the branch is decided and C constructed.
    let out = run(&s, &[0.0, 0.0, 6.0, 0.0, 1.0, 1e-300]).unwrap();
    assert_eq!(out.construction.placed, 1);
    assert_eq!(at(&out.values, c), (3.0, 4.0));
}

#[test]
fn a_third_locus_picks_the_branch() {
    // Both candidates (3, ±4) lie on the circles about A and B; only (3, 4) is 4 from D, so
    // it is taken although the start lies below AB.
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.fixed_point();
    let d = s.fixed_point();
    let c = s.point();
    s.add(Constraint::Distance {
        a,
        b: c,
        distance: 5.0,
    })
    .unwrap();
    s.add(Constraint::Distance {
        a: b,
        b: c,
        distance: 5.0,
    })
    .unwrap();
    s.add(Constraint::Distance {
        a: d,
        b: c,
        distance: 4.0,
    })
    .unwrap();
    let out = run(&s, &[0.0, 0.0, 6.0, 0.0, 3.0, 8.0, 3.0, -1.0]).unwrap();
    assert!(out.components.is_empty());
    assert_eq!(at(&out.values, c), (3.0, 4.0));
}

#[test]
fn slides_and_mirror_images_are_eliminated_exactly() {
    // P on the x axis, R on the y axis, |PR| = 5, Q the mirror image of P across the y axis.
    // Each slide is one unknown (its distance along the line); Q follows P. LM sees two
    // unknowns and one row; as given (SK3a) it carries six unknowns and five rows.
    let mut s = System::new();
    let o = s.fixed_point();
    let ex = s.fixed_point();
    let ey = s.fixed_point();
    let [p, r, q] = [s.point(), s.point(), s.point()];
    s.add(Constraint::PointOnLine { p, a: o, b: ex }).unwrap();
    s.add(Constraint::PointOnLine { p: r, a: o, b: ey })
        .unwrap();
    s.add(Constraint::Distance {
        a: p,
        b: r,
        distance: 5.0,
    })
    .unwrap();
    s.add(Constraint::Symmetric { p, q, a: o, b: ey }).unwrap();
    let start = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 4.0, 0.5, 0.3, 2.5, -3.0, 1.0];
    let out = run(&s, &start).unwrap();
    assert_eq!(out.construction.eliminated, 3);
    assert_eq!(out.construction.unknowns, 2);
    assert_eq!(out.components.len(), 1);
    let comp = out.components[0];
    assert_eq!((comp.unknowns, comp.rows, comp.constraints), (2, 1, 1));
    let (px, py) = at(&out.values, p);
    let (rx, ry) = at(&out.values, r);
    let (qx, qy) = at(&out.values, q);
    // The lines and the mirror hold exactly, not to the zone.
    assert_eq!((py, rx, qy), (0.0, 0.0, 0.0));
    assert_eq!(qx, -px);
    assert!((scx_num::fmath::hypot(px, ry) - 5.0).abs() < 1e-12);

    // As given, LM carries every unknown and row.
    let given = solve_with(
        &s,
        &start,
        Resolution::DEFAULT,
        Prepare::AsGiven,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(given.components[0].unknowns, 6);
    assert_eq!(given.components[0].rows, 5);
}

#[test]
fn a_fixed_class_that_disagrees_is_unmet_exactly() {
    // B.x = A.x + 2 and C.x = B.x + 2, but C is fixed at 5: the class takes B from A and
    // the second offset is unmet by exactly 1.
    let mut s = System::new();
    let a = s.fixed_point();
    let b = s.point();
    let c = s.fixed_point();
    s.add(Constraint::HorizontalDistance {
        a,
        b,
        distance: 2.0,
    })
    .unwrap();
    s.add(Constraint::HorizontalDistance {
        a: b,
        b: c,
        distance: 2.0,
    })
    .unwrap();
    let err = run(&s, &[0.0, 0.0, 1.0, 1.0, 5.0, 1.0]).unwrap_err();
    let SolveError::Inconsistent { unmet, best, .. } = err else {
        panic!("{err:?}")
    };
    assert_eq!(unmet.len(), 1);
    assert_eq!(unmet[0].constraint.index(), 1);
    assert_eq!(unmet[0].residual, 1.0);
    assert_eq!(best[b.x.index()], 2.0);
}

#[test]
fn a_point_with_one_locus_is_left_to_lm() {
    let mut s = System::new();
    let a = s.fixed_point();
    let p = s.point();
    s.add(Constraint::Distance {
        a,
        b: p,
        distance: 5.0,
    })
    .unwrap();
    let out = run(&s, &[0.0, 0.0, 3.0, 3.0]).unwrap();
    assert_eq!(out.construction.placed, 0);
    assert_eq!(out.components.len(), 1);
    assert_eq!(out.components[0].unknowns, 2);
}

#[test]
fn the_new_kinds_measure_what_they_say() {
    // All points fixed: the verdict reports each kind's residual.
    let mut s = System::new();
    let [a, b, m, p, q] = [
        s.fixed_point(),
        s.fixed_point(),
        s.fixed_point(),
        s.fixed_point(),
        s.fixed_point(),
    ];
    s.add(Constraint::HorizontalDistance {
        a,
        b,
        distance: 3.0,
    })
    .unwrap();
    s.add(Constraint::VerticalDistance {
        a,
        b,
        distance: -1.0,
    })
    .unwrap();
    s.add(Constraint::Midpoint { m, a, b }).unwrap();
    s.add(Constraint::Symmetric { p, q, a, b }).unwrap();
    // A (0,0), B (4,0), M (2,0.5), P (1,1), Q (1,-1.25): HD off by 1, VD by 1, M by 0.5 in y,
    // Q's midpoint with P is 0.125 below AB and PQ is square to AB.
    let start = [0.0, 0.0, 4.0, 0.0, 2.0, 0.5, 1.0, 1.0, 1.0, -1.25];
    let err = run(&s, &start).unwrap_err();
    let SolveError::Inconsistent { unmet, .. } = err else {
        panic!("{err:?}")
    };
    let got: Vec<(usize, f64)> = unmet
        .iter()
        .map(|u| (u.constraint.index(), u.residual))
        .collect();
    assert_eq!(got, vec![(0, 1.0), (1, 1.0), (2, 0.5), (3, 0.125)]);
}

#[test]
fn non_finite_offsets_are_refused() {
    let mut s = System::new();
    let a = s.point();
    let b = s.point();
    for distance in [f64::NAN, f64::INFINITY] {
        assert!(matches!(
            s.add(Constraint::HorizontalDistance { a, b, distance }),
            Err(SystemError::BadDistance { .. })
        ));
        assert!(matches!(
            s.add(Constraint::VerticalDistance { a, b, distance }),
            Err(SystemError::BadDistance { .. })
        ));
    }
    // A negative offset is a direction, not an error.
    assert!(
        s.add(Constraint::HorizontalDistance {
            a,
            b,
            distance: -2.0
        })
        .is_ok()
    );
}
