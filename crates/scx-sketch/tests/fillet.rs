// Written for solidcorex. Apache-2.0.
//! Fillet sense (`scx_sketch::fillet`, PF1362) and the one-constraint residual query. The pin's
//! own fillet scenes are replayed in scx-difftest (`t_sketch_sense`); these check the typed
//! refusals and the two turns a solve of a fixed corner can show.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_sketch::fillet::{
    Fillet, FilletError, FilletLine, Sensed, SensedError, fillets_kept, solve_sensed,
};
use scx_sketch::{
    CircleVar, Constraint, Objective, Prepare, ResidualQueryError, StartError, System,
    constraint_residual,
};

/// A fixed corner of 135 degrees: `far1 (0, 0) -> a (10, 0)`, the 45-degree arc about (10, 5)
/// from `a` to `b`, `b -> far2` 10 mm on along the arc's tangent there.
fn corner() -> (System, Vec<f64>, Fillet) {
    let mut sys = System::new();
    let mut x = Vec::new();
    let mut pt = |sys: &mut System, p: (f64, f64)| {
        x.extend([p.0, p.1]);
        sys.fixed_point()
    };
    let far1 = pt(&mut sys, (0.0, 0.0));
    let a = pt(&mut sys, (10.0, 0.0));
    let c = pt(&mut sys, (10.0, 5.0));
    let h = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let b = pt(&mut sys, (10.0 + h, 5.0 - h));
    let far2 = pt(&mut sys, (10.0 + 3.0 * h, 5.0 + h));
    let radius = sys.var();
    x.push(5.0);
    let circle = CircleVar { centre: c, radius };
    sys.add(Constraint::Radius {
        circle,
        radius: 5.0,
    })
    .unwrap();
    let t1 = sys
        .add(Constraint::TangentLineAt {
            circle,
            a: far1,
            b: a,
            p: a,
        })
        .unwrap();
    let t2 = sys
        .add(Constraint::TangentLineAt {
            circle,
            a: b,
            b: far2,
            p: b,
        })
        .unwrap();
    let fillet = Fillet {
        centre: c,
        start: a,
        end: b,
        lines: vec![
            FilletLine {
                touch: a,
                far: far1,
                tangent: t1,
            },
            FilletLine {
                touch: b,
                far: far2,
                tangent: t2,
            },
        ],
    };
    (sys, x, fillet)
}

fn sensed(
    sys: &System,
    fillets: &[Fillet],
    x: &[f64],
    reference: &[f64],
) -> Result<Sensed, SensedError> {
    solve_sensed(
        sys,
        fillets,
        x,
        reference,
        Resolution::DEFAULT,
        Prepare::Construct,
        Objective::Feasible,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

#[test]
fn a_corner_judged_against_itself_is_kept() {
    let (sys, x, f) = corner();
    let s = sensed(&sys, &[f], &x, &x).unwrap();
    assert_eq!(s.swapped, vec![false]);
}

#[test]
fn a_corner_judged_against_its_mirror_keeps_the_arc_its_lines_leave() {
    // Against the mirrored reference the arc's sweep jumps and both lines flip: the turn is a
    // swap, but its lines leave the arc as it lies, so the arc stays the corner's short arc.
    let (sys, x, f) = corner();
    let mut reference = x.clone();
    for i in (0..10).step_by(2) {
        reference[i] = 40.0 - x[i];
    }
    let s = sensed(&sys, &[f], &x, &reference).unwrap();
    assert_eq!(s.swapped, vec![false]);
}

#[test]
fn a_corner_whose_lines_cut_back_through_the_arc_is_swapped() {
    // The arc stored from `b` to `a`: its 315-degree complement, both lines cutting back
    // through it. Against a reference where the lines left the short arc, the solve swaps it.
    let (sys, x, mut f) = corner();
    let mut reference = x.clone();
    for i in (0..10).step_by(2) {
        reference[i] = 40.0 - x[i];
    }
    core::mem::swap(&mut f.start, &mut f.end);
    let s = sensed(&sys, &[f], &x, &reference).unwrap();
    assert_eq!(s.swapped, vec![true]);
}

#[test]
fn a_swap_that_leaves_an_along_arc_point_off_is_refused() {
    let (mut sys, mut x, mut f) = corner();
    let m = sys.fixed_point();
    // At the middle of the 315-degree arc from `b` round to `a`: 112.5 degrees about (10, 5).
    let (s, c) = scx_num::fmath::sin_cos(112.5f64.to_radians());
    x.extend([10.0 + 5.0 * c, 5.0 + 5.0 * s]);
    core::mem::swap(&mut f.start, &mut f.end);
    let along = sys
        .add(Constraint::PointAlongArc {
            p: m,
            centre: f.centre,
            start: f.start,
            end: f.end,
            t: 0.5,
        })
        .unwrap();
    assert!(constraint_residual(&sys, along, &x).unwrap() < 1e-9);
    let mut reference = x.clone();
    for i in (0..10).step_by(2) {
        reference[i] = 40.0 - x[i];
    }
    match sensed(&sys, &[f], &x, &reference) {
        Err(SensedError::Folded { constraints }) => assert_eq!(constraints, vec![along]),
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_fillet_is_checked_before_the_solve() {
    let (sys, x, f) = corner();
    let mut g = f.clone();
    g.lines[1].touch = g.lines[1].far;
    assert!(matches!(
        sensed(&sys, &[g], &x, &x),
        Err(SensedError::Fillet {
            index: 0,
            cause: FilletError::TouchNotAnEnd { line: 1 }
        })
    ));
    let mut g = f.clone();
    g.lines.push(f.lines[0]);
    assert!(matches!(
        sensed(&sys, &[g], &x, &x),
        Err(SensedError::Fillet {
            index: 0,
            cause: FilletError::TooManyLines
        })
    ));
    let mut other = System::new();
    for _ in 0..20 {
        other.point();
    }
    let far = other.point();
    let mut g = f;
    g.lines[0].far = far;
    assert!(matches!(
        sensed(&sys, &[g], &x, &x),
        Err(SensedError::Fillet {
            index: 0,
            cause: FilletError::UnknownVar { .. }
        })
    ));
}

#[test]
fn one_constraint_residual_reads_the_constraint_as_given() {
    let (sys, mut x, f) = corner();
    let t1 = f.lines[0].tangent;
    assert!(constraint_residual(&sys, t1, &x).unwrap() < 1e-12);
    // The first line turned off square to the radius: its far end 1 mm up, the touch row the
    // radius (0, -5) along its direction (10, -1) / sqrt(101).
    x[1] = 1.0;
    let r = constraint_residual(&sys, t1, &x).unwrap();
    assert!((r - 5.0 / 101f64.sqrt()).abs() < 1e-12, "{r}");
}

#[test]
fn one_constraint_residual_refuses_by_type() {
    let (sys, x, f) = corner();
    let t1 = f.lines[0].tangent;
    let missing = {
        let mut s = sys.clone();
        let p = s.point();
        s.add(Constraint::Horizontal { a: p, b: p }).unwrap()
    };
    assert_eq!(
        constraint_residual(&sys, missing, &x),
        Err(ResidualQueryError::UnknownConstraint {
            constraint: missing
        })
    );
    assert_eq!(
        constraint_residual(&sys, t1, &x[..3]),
        Err(ResidualQueryError::Values(StartError::Length {
            expected: 11,
            given: 3
        }))
    );
    let mut bad = x.clone();
    bad[0] = f64::NAN;
    assert!(matches!(
        constraint_residual(&sys, t1, &bad),
        Err(ResidualQueryError::Values(StartError::NotFinite { .. }))
    ));
}

#[test]
fn fillets_kept_tells_a_kept_corner_from_a_mirrored_one() {
    let (_, x, f) = corner();
    let mut moved = x.clone();
    for i in (0..10).step_by(2) {
        moved[i] += 3.0;
    }
    assert!(fillets_kept(core::slice::from_ref(&f), &x, &moved));
    let mut mirrored = x.clone();
    for i in (0..10).step_by(2) {
        mirrored[i] = 40.0 - x[i];
    }
    assert!(!fillets_kept(&[f], &x, &mirrored));
}
