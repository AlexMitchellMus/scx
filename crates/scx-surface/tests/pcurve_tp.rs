// Written for solidcorex. Apache-2.0.
//! Truth tests for exact pcurves (research 81, TP-curve-a; 02 §8.5): a spline in a plane over an
//! interval whose last even step rounds one place past its end is still mapped, and the pcurve
//! of a plane curve is its own knots and its points in the plane's own coordinates. Every expected value is a
//! closed form or an invariant; none is read from the pin or from an earlier run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface, pcurve_of};

/// A cubic over `[t0, t1]` whose last even step `t0 + (t1 - t0) * 1.0` rounds one place past
/// `t1`: the pcurve over `[t0, t1]` is a NURBS curve of the plane's coordinates (the points'
/// `x` and `y`, the plane being the world's), and at the parameter past the end, and at every
/// even step, it lifts to the curve's own point there.
#[test]
fn a_spline_on_a_plane_whose_even_steps_round_past_its_end_is_mapped() {
    let (t0, t1) = (0.013_209_624_271_103_393_f64, 1.298_584_383_375_228_6_f64);
    assert!(
        t0 + (t1 - t0) * 1.0 > t1,
        "the even step rounds past the end"
    );
    let points = vec![
        [1.0, 2.0, 0.0],
        [2.0, 3.5, 0.0],
        [3.5, 1.0, 0.0],
        [4.0, 2.5, 0.0],
    ];
    let mut knots = vec![t0; 4];
    knots.extend([t1; 4]);
    let n = NurbsCurve::new(
        KnotVector::new(3, knots.clone()).unwrap(),
        points.clone(),
        None,
    )
    .unwrap();
    let curve = Curve::Nurbs(Arc::new(n));
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let res = Resolution::new(Length::from_mm(2e-9)).unwrap();
    let over = Extent1d::new(t0, t1).unwrap();
    let pc = pcurve_of(&curve, &plane, over, res).unwrap();
    let Curve2::Nurbs(own) = &pc else {
        panic!("{pc:?}");
    };
    // The curve's own knots, and its points as the plane's coordinates: nothing is refitted.
    assert_eq!(own.knots(), knots.as_slice());
    assert_eq!(own.points().len(), points.len());
    for (q, p) in own.points().iter().zip(&points) {
        assert!(
            (q[0] - p[0]).abs() < 1e-12 && (q[1] - p[1]).abs() < 1e-12,
            "{q:?} {p:?}"
        );
    }
    for i in 0..=64 {
        let t = t0 + (t1 - t0) * (f64::from(i) / 64.0);
        let want = curve.point(t);
        let got = plane.point(pc.point(t));
        assert!(
            (got - want).length() <= 1e-12,
            "at {t}: {got:?} against {want:?}"
        );
    }
    // The ends are the end points' own coordinates in the plane.
    for (t, p) in [(t0, points[0]), (t1, points[3])] {
        let uv = pc.point(t);
        assert!(
            (uv.x - p[0]).abs() < 1e-12 && (uv.y - p[1]).abs() < 1e-12,
            "{t}: {uv:?}"
        );
    }
}
