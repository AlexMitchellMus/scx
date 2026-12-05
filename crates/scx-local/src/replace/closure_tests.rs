// Written for solidcorex. Apache-2.0.
//! [`closure`], [`across_closure`] and [`run_holding`] on a curve closed on a point with no
//! period: a unit square traced as one degree-1 NURBS, closed at the origin (t = 0 and t = 4).

use super::*;
use scx_nurbs::KnotVector;

const TOL: f64 = 1e-9;

/// A square traced from the origin, one unit of parameter a side, ending at `last`.
fn traced(last: [f64; 3]) -> Curve {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        last,
    ];
    Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts, None).unwrap()))
}

/// The square (0,0) (1,0) (1,1) (0,1) (0,0), closed at the origin.
fn square() -> Curve {
    traced([0.0, 0.0, 0.0])
}

/// The same square open: its last side stops short of the origin.
fn open_square() -> Curve {
    traced([0.0, 0.5, 0.0])
}

#[test]
fn a_curve_closed_on_a_point_has_a_closure_and_an_open_one_none() {
    let d = closure(&square(), TOL).unwrap();
    assert_eq!((d.min(), d.max()), (0.0, 4.0));
    assert!(closure(&open_square(), TOL).is_none());
}

/// A run from (1,1) on to the origin, whose foot there came back at 0, ends at the domain's
/// high end rather than not at all (the torii fillet's spoke, PF1198); one starting there,
/// whose foot came back at 4, starts at the low end.
#[test]
fn a_run_ending_at_the_closure_ends_at_the_high_end() {
    assert_eq!(across_closure(&square(), 2.0, 0.0, TOL), (2.0, 4.0));
    assert_eq!(across_closure(&square(), 4.0, 2.0, TOL), (0.0, 2.0));
}

/// A run that already comes after its start, or one on a curve that does not close, is kept.
#[test]
fn a_run_in_order_or_on_an_open_curve_is_kept() {
    assert_eq!(across_closure(&square(), 1.0, 3.0, TOL), (1.0, 3.0));
    assert_eq!(across_closure(&open_square(), 2.0, 0.0, TOL), (2.0, 0.0));
}

/// The run between the origin and (0,1) that holds (0,0.5) is the last side, [3, 4], not the
/// three sides [0, 3] that the feet 0 and 3 span; the one holding (1,0.5) is [0, 3].
#[test]
fn the_run_holding_a_middle_point_takes_the_closure_at_its_other_end() {
    assert_eq!(run_holding(&square(), 0.0, 3.0, 3.5, TOL), (3.0, 4.0));
    assert_eq!(run_holding(&square(), 3.0, 4.0, 0.5, TOL), (0.0, 3.0));
    assert_eq!(run_holding(&square(), 0.0, 3.0, 1.5, TOL), (0.0, 3.0));
    assert_eq!(run_holding(&open_square(), 0.0, 3.0, 3.5, TOL), (0.0, 3.0));
}
