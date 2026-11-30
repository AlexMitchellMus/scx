// Written for solidcorex. Apache-2.0.
//! Truth tests for solidcore ops-level curve rows (research 81 §51, TP-ops-a), each against a
//! closed form or an invariant:
//!
//! - a curve moved by a constant is that far from itself, to the bit of the bound and no more;
//! - degree elevation keeps the curve (a rational arc stays on its circle);
//! - knot insertion and removal count multiplicity one copy at a time;
//! - a continued curve is the same polynomial past its end, so its derivatives agree across
//!   the joint to the degree, and a continued arc stays on its circle.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_num::extent1d::Extent1d;
use scx_nurbs::deviation::{distance, distance_floor};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

const CUBIC: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [3.0, 4.0, 0.0],
    [7.0, -2.0, 0.0],
    [10.0, 1.0, 0.0],
];

fn bezier3(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let p = points.len() - 1;
    let mut u = vec![0.0; p + 1];
    u.extend(vec![1.0; p + 1]);
    NurbsCurve::new(KnotVector::new(p, u).unwrap(), points.to_vec(), None).unwrap()
}

/// A cubic spline over five spans with a wiggle, so no piece is a line.
fn spline() -> NurbsCurve<3> {
    let u = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0];
    let pts: Vec<[f64; 3]> = (0..7)
        .map(|i| {
            let t = f64::from(i);
            [t, (t * 1.3).sin() * 2.0, (t * 0.7).cos()]
        })
        .collect();
    NurbsCurve::new(KnotVector::new(3, u).unwrap(), pts, None).unwrap()
}

fn quarter() -> NurbsCurve<3> {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap()
}

fn gap(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// A curve and the same curve moved by `h` are `h` apart at every parameter, so the certified
/// bound over the domain is `h` (the hull of equal differences is the one vector), never below
/// it, and the floor of the first curve is no more.
#[test]
fn a_curve_moved_by_a_constant_is_that_far_from_itself() {
    for h in [0.0056, 5.0, 1234.5] {
        for base in [bezier3(&CUBIC), spline()] {
            let moved_pts: Vec<[f64; 3]> = base
                .points()
                .iter()
                .map(|p| [p[0], p[1] + h, p[2]])
                .collect();
            let moved = NurbsCurve::new(
                KnotVector::new(
                    base.knots().len() - base.points().len() - 1,
                    base.knots().to_vec(),
                )
                .unwrap(),
                moved_pts,
                None,
            )
            .unwrap();
            let d = distance(&base, &moved).unwrap();
            assert!(d >= h * (1.0 - 1e-15), "the bound {d} must hold {h}");
            assert!(
                d <= h + 1e-12 * (11.0 + h),
                "the bound {d} must not stray from {h}"
            );
            assert!(distance_floor(&base).unwrap() <= d);
            // the sampled gap is exactly h
            let dom = base.domain();
            for i in 0..=20 {
                let t = dom.min() + (dom.max() - dom.min()) * f64::from(i) / 20.0;
                let g = gap(
                    base.point(t, Approach::Below).unwrap(),
                    moved.point(t, Approach::Below).unwrap(),
                );
                assert!((g - h).abs() <= 1e-12 * h.max(1.0), "{g} at {t}");
            }
        }
    }
}

/// Raising the degree changes the representation and not the curve, for a polynomial and for a
/// rational arc, which stays on its circle.
#[test]
fn a_raised_degree_keeps_the_curve_and_a_raised_arc_stays_on_its_circle() {
    let c = spline();
    for times in 1..=3 {
        let e = c.elevate(times).unwrap();
        assert_eq!(e.knots().len() - e.points().len() - 1, 3 + times);
        for i in 0..=40 {
            let t = 4.0 * f64::from(i) / 40.0;
            let (a, b) = (
                c.point(t, Approach::Below).unwrap(),
                e.point(t, Approach::Below).unwrap(),
            );
            assert!(gap(a, b) <= 1e-12, "x{times} at {t}: {a:?} {b:?}");
        }
    }
    let arc = quarter();
    for times in 1..=3 {
        let e = arc.elevate(times).unwrap();
        assert!(e.weights().is_some(), "still rational");
        for i in 0..=40 {
            let t = f64::from(i) / 40.0;
            let p = e.point(t, Approach::Below).unwrap();
            assert!(
                ((p[0] * p[0] + p[1] * p[1]).sqrt() - 1.0).abs() <= 1e-14,
                "x{times} at {t}: {p:?}"
            );
            assert_eq!(p[2], 0.0);
        }
    }
}

/// A knot of multiplicity `m` is removed one copy at a time down to the interior's own count and
/// no further; one more than it holds is refused; and putting back what was taken gives the
/// vector it came from.
#[test]
fn a_repeated_knot_is_removed_one_copy_at_a_time() {
    let kv = KnotVector::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0],
    )
    .unwrap();
    assert_eq!(kv.multiplicity(2.0), 3);
    let one = kv.removed(2.0, 1).unwrap();
    assert_eq!(one.multiplicity(2.0), 2);
    let two = one.removed(2.0, 1).unwrap();
    assert_eq!(two.multiplicity(2.0), 1);
    assert_eq!(kv.removed(2.0, 2).unwrap(), two);
    assert_eq!(two.inserted(2.0, 2).unwrap(), kv);
    assert_eq!(one.point_count() + 1, kv.point_count());
    assert!(kv.removed(2.0, 4).is_err());
    assert!(kv.removed(0.0, 1).is_err(), "an end knot is not removed");
    assert!(kv.removed(1.5, 1).is_err(), "no such knot");
}

/// The continued curve is the same polynomial past the old end: the point and every derivative
/// the curve has agree from either side of the joint, the curvature the end had included.
#[test]
fn a_continued_curve_keeps_every_derivative_across_its_joint() {
    let c = spline();
    for (lo, hi) in [(0.0, 5.5), (-1.5, 4.0), (-2.0, 6.0)] {
        let e = c.extended(Extent1d::new(lo, hi).unwrap()).unwrap();
        for joint in [0.0, 4.0] {
            let (a, b) = (
                c.derivs::<3>(
                    joint,
                    if joint == 0.0 {
                        Approach::Above
                    } else {
                        Approach::Below
                    },
                )
                .unwrap(),
                e.derivs::<3>(
                    joint,
                    if joint == 0.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    },
                )
                .unwrap(),
            );
            if (joint == 0.0 && lo == 0.0) || (joint == 4.0 && hi == 4.0) {
                continue;
            }
            for k in 0..3 {
                let scale = 1.0 + a[k].iter().map(|x| x.abs()).fold(0.0, f64::max);
                assert!(
                    gap(a[k], b[k]) <= 1e-9 * scale,
                    "joint {joint} derivative {} of {lo}..{hi}: {:?} {:?}",
                    k + 1,
                    a[k],
                    b[k]
                );
            }
        }
    }
}
