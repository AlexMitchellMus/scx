// Written for solidcorex. Apache-2.0.
//! The work budget and stop of the native-edge reads (PF1390: the pin's `*_within` reads and
//! their `NET_WORK`). A net past the pin's 4096 controls reads exactly under the default
//! (unlimited) budget, refuses `Exhausted` under a budget too small for it, and `Stopped` under
//! a set stop; the work charged does not depend on the budget given.

#![allow(missing_docs, clippy::unwrap_used, clippy::cast_precision_loss)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{
    SketchImage, SketchPiece, SketchProjectionError, classify_pieces, has_parallel_projection,
    project_edge_curve, read_in_plane,
};

/// More controls than the pin reads in its plain form (4096) or at all in a sketch workflow
/// (9500, `WHOLE_EDGE_CONTROLS`).
const BIG: usize = 10_000;

fn xy(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A cubic wave of `n` controls at height 2, uniform knots over 0 to 1.
fn wave(n: usize) -> (Curve, Extent1d) {
    let spans = n - 3;
    let mut knots = vec![0.0; 4];
    knots.extend((1..spans).map(|i| i as f64 / spans as f64));
    knots.extend([1.0; 4]);
    let points = (0..n)
        .map(|i| [i as f64 * 0.01, if i % 2 == 0 { 0.0 } else { 0.3 }, 2.0])
        .collect();
    let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    (Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
}

fn read(c: &Curve, e: Extent1d, budget: &mut Budget, stop: &Stop) -> Option<Vec<SketchPiece>> {
    read_in_plane(c, e, &xy(0.0), 1e-6, budget, stop).unwrap()
}

#[test]
fn a_net_past_the_pins_caps_reads_exactly_under_the_default_budget() {
    let (c, e) = wave(BIG);
    let mut budget = Budget::unlimited();
    let pieces = read(&c, e, &mut budget, &Stop::new()).unwrap();
    let [SketchPiece::Spline(s)] = pieces.as_slice() else {
        panic!("{pieces:?}")
    };
    assert_eq!(s.points().len(), BIG);
    let Curve::Nurbs(n) = &c else { unreachable!() };
    for (p, q) in s.points().iter().zip(n.points()) {
        assert_eq!((p[0], p[1]), (q[0], q[1]), "control points moved exactly");
    }
    // one unit for each control point moved into the plane: a polynomial net is no arc
    assert_eq!(budget.used(), BIG as u64);
    assert!(has_parallel_projection(&c, e, &xy(5.0), 1e-6, &mut budget, &Stop::new()).unwrap());
    // the classification merges joints (`k n` visits, seconds on a net past 4096): a short one
    let (c, e) = wave(600);
    let images = project_edge_curve(
        &c,
        e,
        &xy(0.0),
        1e-6,
        64,
        1e6,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(images.len() > 1, "split to the 64-control limit");
    assert!(
        images
            .iter()
            .all(|i| matches!(i, SketchImage::Spline { .. }))
    );
}

#[test]
fn a_budget_too_small_for_the_net_refuses_exhausted() {
    let (c, e) = wave(BIG);
    let limit = BIG as u64 - 1;
    let got = read_in_plane(&c, e, &xy(0.0), 1e-6, &mut Budget::new(limit), &Stop::new());
    assert_eq!(
        got,
        Err(SketchProjectionError::Exhausted(Exhausted { limit }))
    );
    let got = has_parallel_projection(&c, e, &xy(0.0), 1e-6, &mut Budget::new(limit), &Stop::new());
    assert_eq!(
        got,
        Err(SketchProjectionError::Exhausted(Exhausted { limit }))
    );
    // exactly enough reads it, the same as the default budget
    let mut exact = Budget::new(BIG as u64);
    let mut unlimited = Budget::unlimited();
    assert_eq!(
        read(&c, e, &mut exact, &Stop::new()),
        read(&c, e, &mut unlimited, &Stop::new())
    );
    assert_eq!(exact.used(), unlimited.used());
}

#[test]
fn a_shared_budget_reads_edges_in_order_until_it_runs_out() {
    // the pin's NET_WORK shared among every read of a body: two nets of BIG under a budget
    // for one and a half
    let (c, e) = wave(BIG);
    let mut shared = Budget::new(BIG as u64 * 3 / 2);
    assert!(read(&c, e, &mut shared, &Stop::new()).is_some());
    assert!(matches!(
        read_in_plane(&c, e, &xy(0.0), 1e-6, &mut shared, &Stop::new()),
        Err(SketchProjectionError::Exhausted(_))
    ));
}

#[test]
fn a_set_stop_refuses_stopped() {
    let (c, e) = wave(BIG);
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let got = read_in_plane(&c, e, &xy(0.0), 1e-6, &mut budget, &stop);
    assert_eq!(got, Err(SketchProjectionError::Stopped(Stopped)));
    let got = project_edge_curve(&c, e, &xy(0.0), 1e-6, 64, 1e6, &mut budget, &stop);
    assert_eq!(got, Err(SketchProjectionError::Stopped(Stopped)));
}

#[test]
fn the_joint_merge_is_charged_before_it_runs() {
    const N: usize = 500;
    let (c, e) = wave(N);
    let pieces = read(&c, e, &mut Budget::unlimited(), &Stop::new()).unwrap();
    // N controls, N - 4 distinct interior knots: the merge alone costs far more than the
    // classification's one unit per control
    let merge = (N - 4) as u64 * N as u64;
    let got = classify_pieces(
        &xy(0.0),
        &pieces,
        64,
        1e6,
        &mut Budget::new(merge - 1),
        &Stop::new(),
    );
    assert!(
        matches!(got, Err(SketchProjectionError::Exhausted(_))),
        "{got:?}"
    );
    let mut enough = Budget::new(merge + 2 * N as u64);
    assert!(classify_pieces(&xy(0.0), &pieces, 64, 1e6, &mut enough, &Stop::new()).is_ok());
}
