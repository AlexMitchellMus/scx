// Written for solidcorex. Apache-2.0.
//! The curves seen in two views (row `IN4`): the pin's four tests of
//! `intersect::views::curves_from_views`, each meeting curve judged against the closed form
//! of its views (Bernstein's form of the side and plan curves, none of the evaluators).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_ssi::general::Branch;
use scx_ssi::views::{ViewsError, curves_from_views};

/// The Bézier curve on `q`.
fn bezier<const N: usize>(q: [[f64; 3]; N]) -> NurbsCurve<3> {
    let mut knots = vec![0.0; N];
    knots.extend([1.0; N]);
    NurbsCurve::new(KnotVector::new(N - 1, knots).unwrap(), q.to_vec(), None).unwrap()
}

/// The side view, z = f(x) in the plane y = 0, x = 9 t; its slope at most 1.
const SIDE: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [3.0, 0.0, 2.0],
    [6.0, 0.0, -1.0],
    [9.0, 0.0, 1.0],
];

/// The plan view, y = g(x) in the plane z = 0, x = shift - 3 + 15 t; its slope at most 0.6.
fn plan(shift: f64) -> [[f64; 3]; 4] {
    [
        [shift - 3.0, 1.0, 0.0],
        [shift + 2.0, 4.0, 0.0],
        [shift + 7.0, 2.0, 0.0],
        [shift + 12.0, 5.0, 0.0],
    ]
}

/// The point at `t` of the Bézier curve `q`, in Bernstein's form, and its derivative.
fn bernstein<const N: usize>(q: &[[f64; 3]; N], t: f64) -> ([f64; 3], [f64; 3]) {
    let n = N - 1;
    // The Bernstein basis function k of degree n at t.
    let b = |k: usize, n: usize, t: f64| -> f64 {
        let c = (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64);
        let pow = |x: f64, e: usize| (0..e).fold(1.0, |acc, _| acc * x);
        c * pow(t, k) * pow(1.0 - t, n - k)
    };
    let mut p = [0.0; 3];
    let mut d = [0.0; 3];
    for k in 0..=n {
        let w = b(k, n, t);
        for i in 0..3 {
            p[i] += w * q[k][i];
        }
        if k < n {
            let w = n as f64 * b(k, n - 1, t);
            for i in 0..3 {
                d[i] += w * (q[k + 1][i] - q[k][i]);
            }
        }
    }
    (p, d)
}

/// The parameter of `q` (increasing in x) where its x is `x`, by bisection.
fn at_x<const N: usize>(q: &[[f64; 3]; N], x: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..100 {
        let m = 0.5 * (lo + hi);
        if bernstein(q, m).0[0] < x {
            lo = m;
        } else {
            hi = m;
        }
    }
    0.5 * (lo + hi)
}

fn views(
    a: &NurbsCurve<3>,
    da: Vec3,
    b: &NurbsCurve<3>,
    db: Vec3,
) -> Result<Vec<Branch>, ViewsError> {
    curves_from_views(
        a,
        da,
        b,
        db,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|v| {
        // the march proves each crossing run of these views: no retry is owed (PF1216)
        assert_eq!(v.owed, None);
        v.branches
    })
}

/// Each branch's points lie on both views to `2 tol (1 + slope)` (a gap along the view's
/// other axis is at most the distance times `sqrt(1 + slope²)`; twice the approximation
/// length, as the pin's test allows); the x range they cover.
fn check<const N: usize, const M: usize>(
    branches: &[Branch],
    side: &[[f64; 3]; N],
    plan: &[[f64; 3]; M],
) -> (f64, f64) {
    let tol = Resolution::DEFAULT.approx().mm();
    assert!(!branches.is_empty());
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for br in branches {
        let c = &br.curve;
        let d = c.domain();
        for i in 0..=512 {
            let t = d.min() + (d.max() - d.min()) * f64::from(i) / 512.0;
            let x = c.point(t, Approach::Below).unwrap();
            (lo, hi) = (lo.min(x[0]), hi.max(x[0]));
            let (q, dq) = bernstein(side, at_x(side, x[0]));
            let allowed = 2.0 * tol * (1.0 + (dq[2] / dq[0]).abs());
            assert!(
                (q[2] - x[2]).abs() <= allowed,
                "off the side view: {x:?} against {q:?}"
            );
            let (q, dq) = bernstein(plan, at_x(plan, x[0]));
            let allowed = 2.0 * tol * (1.0 + (dq[1] / dq[0]).abs());
            assert!(
                (q[1] - x[1]).abs() <= allowed,
                "off the plan view: {x:?} against {q:?}"
            );
        }
    }
    (lo, hi)
}

#[test]
fn a_side_and_a_plan_view_meet_in_the_curve_seen_in_both() {
    let tol = Resolution::DEFAULT.approx().mm();
    let p = plan(0.0);
    let br = views(&bezier(SIDE), Vec3::Y, &bezier(p), Vec3::new(0.0, 0.0, 3.0)).unwrap();
    let (lo, hi) = check(&br, &SIDE, &p);
    // The whole of the side view's run is seen.
    assert!(
        lo.abs() <= 2.0 * tol && (hi - 9.0).abs() <= 2.0 * tol,
        "from {lo} to {hi}"
    );
}

/// A side view in y = 0 and a plan view in z = 0 at model scale, about 170 mm across.
const SIDE_Q: [[f64; 3]; 3] = [
    [-92.06693847750134, 0.0, -39.76423812596792],
    [0.0, 0.0, 18.451591211372346],
    [73.55298836314594, 0.0, 15.024361734430357],
];
const PLAN_Q: [[f64; 3]; 3] = [
    [-16.758544054811637, -82.27159357644084, 0.0],
    [42.459806193714414, -83.42331426400659, 0.0],
    [76.37870944288886, -34.86770213654586, 0.0],
];

#[test]
fn views_at_model_scale_meet_within_the_tolerance() {
    let tol = Resolution::DEFAULT.approx().mm();
    let br = views(&bezier(SIDE_Q), Vec3::Y, &bezier(PLAN_Q), Vec3::Z).unwrap();
    let (lo, hi) = check(&br, &SIDE_Q, &PLAN_Q);
    // The overlap of the two runs: from the plan view's start to the side view's end.
    assert!(
        (lo - PLAN_Q[0][0]).abs() <= 2.0 * tol && (hi - SIDE_Q[2][0]).abs() <= 2.0 * tol,
        "from {lo} to {hi}"
    );
}

#[test]
fn parallel_or_zero_directions_are_refused() {
    let (a, b) = (bezier(SIDE), bezier(plan(0.0)));
    let y = Vec3::Y;
    for (da, db, want) in [
        (y, Vec3::new(0.0, -2.0, 0.0), ViewsError::Parallel),
        (y, y, ViewsError::Parallel),
        (Vec3::ZERO, Vec3::Z, ViewsError::Direction),
        (y, Vec3::new(f64::NAN, 0.0, 1.0), ViewsError::Direction),
    ] {
        assert_eq!(views(&a, da, &b, db).unwrap_err(), want);
    }
}

#[test]
fn views_whose_runs_do_not_overlap_do_not_meet() {
    // The plan view moved to x in [20, 35], past the side view's [0, 9].
    let e = views(&bezier(SIDE), Vec3::Y, &bezier(plan(23.0)), Vec3::Z).unwrap_err();
    assert_eq!(e, ViewsError::DoNotMeet);
}
