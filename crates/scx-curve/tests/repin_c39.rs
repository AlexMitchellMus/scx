// Written for solidcorex. Apache-2.0.
//! The least distance of two curved edges (solidcore #42521), held to a closed form: an arc of the
//! parabola `4 f y = x^2` and a circle centred on its axis, `h` up. This kernel's search
//! ([`Curve::pair_extreme`]) gave it before the pin did.

#![allow(clippy::unwrap_used)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Circle, Curve, PairGoal, Seen};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

/// The parabola from `x = from` to `x = to` as one rational quadratic. The weights `1, w, w^2`
/// leave the curve as it is and crowd its parameter towards one end.
fn parabola(f: f64, [from, to]: [f64; 2], w: f64) -> Curve {
    let y = |a: f64, b: f64| a * b / (4.0 * f);
    let points = vec![
        [from, y(from, from), 0.0],
        [0.5 * (from + to), y(from, to), 0.0],
        [to, y(to, to), 0.0],
    ];
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = NurbsCurve::new(knots, points, Some(vec![1.0, w, w * w])).unwrap();
    Curve::Nurbs(Arc::new(net))
}

/// How far the centre, `h` up the axis, is from the arc. The distance has its turning points at
/// the vertex and, past `h = 2 f`, on both sides of it at `x^2 = 4 f (h - 2 f)`; the ends count too.
fn from_centre(f: f64, [from, to]: [f64; 2], h: f64) -> f64 {
    let side = (4.0 * f * (h - 2.0 * f)).max(0.0).sqrt();
    [from, to, 0.0, side, -side]
        .into_iter()
        .filter(|&x| from <= x && x <= to)
        .map(|x| scx_num::fmath::hypot(x, h - x * x / (4.0 * f)))
        .fold(f64::INFINITY, f64::min)
}

/// Close to `h = 2 f` the three turning points run together and the valley is flat over a long
/// stretch; a trim leaves out one or both of the outer ones.
#[test]
fn a_parabola_and_a_circle_on_its_axis_are_as_far_apart_as_their_nearest_points() {
    let whole = |end: f64| Extent1d::new(0.0, end).unwrap();
    let r = 1.5;
    for f in [3.0, 8.0] {
        for h in [1.4, 1.99, 2.0, 2.01, 2.3, 4.0].map(|k| k * f) {
            let frame = Frame::new(
                Point3::new(0.0, h, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let circle =
                Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
            for ends in [[-30.0, 30.0], [-2.0, 45.0], [-50.0, 1.0], [4.0, 60.0]] {
                let want = from_centre(f, ends, h) - r;
                for w in [1.0, 0.2, 6.0] {
                    let arc = parabola(f, ends, w);
                    for (a, ia, b, ib) in [
                        (&arc, whole(1.0), &circle, whole(TAU)),
                        (&circle, whole(TAU), &arc, whole(1.0)),
                    ] {
                        let got = a
                            .pair_extreme(
                                ia,
                                b,
                                ib,
                                PairGoal::Nearest,
                                Seen::Whole,
                                1e-7,
                                &mut Budget::new(1 << 22),
                                &Stop::new(),
                            )
                            .unwrap();
                        assert!(
                            (got.distance - want).abs() < 1e-6,
                            "f {f}, h {h}, {ends:?}, w {w}: {} for {want}",
                            got.distance
                        );
                        let apart = a.point(got.at[0]).distance(b.point(got.at[1]));
                        assert!((apart - got.distance).abs() < 1e-9, "{apart}");
                    }
                }
            }
        }
    }
}
