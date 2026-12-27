// Written for solidcorex. Apache-2.0.
//! The width of a slit and the work of reading it, on curves made by hand.

use scx_curve::Line;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath::powi;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::{Budget, Curve, Drawn, Extent1d, Point3, Vec3, boxed, by_spans, width_across};

const UP: Vec3<f64> = Vec3 {
    x: 0.0,
    y: 0.0,
    z: 1.0,
};

fn over(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// A line that leans by 41 h / 8 a unit of height, h = 2^-19, at x = 2^33, where coordinates are h
/// apart: its two ends, 41 h / 8 apart across, are stored 6 h = 1.144e-5 apart. The width is no less
/// than that, though the points the curve gives there are the stored ones and its tangent tells
/// 9.78e-6; the same with the edge reversed. At x = 0 the same line is 9.78e-6 wide.
#[test]
fn a_width_is_no_less_than_the_stored_ends_are_apart() {
    let h = powi(2.0, -19);
    let width = |x: f64, back: bool| {
        let d = Vec3::new(41.0 * h / 8.0, 0.0, 1.0);
        let (d, interval) = if back {
            (d * -1.0, over(-35.0 / 32.0, -3.0 / 32.0))
        } else {
            (d, over(3.0 / 32.0, 35.0 / 32.0))
        };
        let curve = Curve::Line(Line::new(Point3::new(x, 0.0, 0.0), d).unwrap());
        let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
        let edge = Drawn {
            curve: &curve,
            interval: &interval,
            ends,
        };
        let w = width_across(&edge, UP, &mut Budget::unlimited(), &Stop::new()).unwrap();
        (w, (ends[1].x - ends[0].x).abs())
    };
    for back in [false, true] {
        let (w, stored) = width(powi(2.0, 33), back);
        assert_eq!(stored, 6.0 * h);
        assert!(6.0 * h <= w && w < 6.01 * h, "{w:e}");
        let (w, _) = width(0.0, back);
        assert!((w / (41.0 * h / 8.0) - 1.0).abs() < 1e-7, "{w:e}");
    }
}

/// The straight way from (0, 0, 0) to (2^-14, 0, 8) in `n` spans, its weights 1 and 2 by turns or
/// none.
fn straight(n: u32, rational: bool) -> Curve {
    let at = |i: u32| f64::from(i) / f64::from(n);
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(at));
    knots.push(1.0);
    let points = (0..=n)
        .map(|i| [at(i) * powi(2.0, -14), 0.0, at(i) * 8.0])
        .collect();
    let weights = rational.then(|| (0..=n).map(|i| f64::from(1 + i % 2)).collect());
    let knots = KnotVector::new(1, knots).unwrap();
    Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(knots, points, weights).unwrap(),
    ))
}

/// A straight spline of 5,000 spans is as wide as its twin of one and has the same box, and is
/// charged for each span it is read over, where the twin costs a unit a piece: one unit short runs
/// out, and a stop set while it is read ends it before the next 256 spans.
#[test]
fn a_dense_curve_is_charged_by_its_spans() {
    let all = over(0.0, 1.0);
    let ends = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(powi(2.0, -14), 0.0, 8.0),
    ];
    let width = |curve: &Curve, budget: &mut Budget, stop: &Stop| {
        let edge = Drawn {
            curve,
            interval: &all,
            ends,
        };
        width_across(&edge, UP, budget, stop)
    };
    for rational in [false, true] {
        let (dense, one) = (straight(5000, rational), straight(1, rational));
        let go = Stop::new();
        let mut used = [[0; 2]; 2];
        for (c, used) in [&dense, &one].into_iter().zip(&mut used) {
            let mut b = Budget::unlimited();
            let w = width(c, &mut b, &go).unwrap();
            assert!(w >= powi(2.0, -14), "{w:e}");
            if !rational {
                assert!(w < powi(2.0, -14) * (1.0 + 1e-6), "{w:e}");
            }
            used[0] = b.used();
            let mut b = Budget::unlimited();
            let [lo, hi] = boxed(c, &all, &mut b, &go).unwrap();
            assert!((lo - ends[0]).length() < 1e-9 && (hi - ends[1]).length() < 1e-9);
            used[1] = b.used();
        }
        assert_eq!(used[1], [16, 1]);
        assert!(
            used[0].iter().all(|&u| (5000..5200).contains(&u)),
            "{used:?}"
        );

        let short = |n: u64| Budget::new(n - 1);
        let e = width(&dense, &mut short(used[0][0]), &go).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted);
        let e = boxed(&dense, &all, &mut short(used[0][1]), &go).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted);

        let (stop, mut b, mut reads) = (Stop::new(), Budget::unlimited(), 0);
        let e = by_spans(&dense, (0.0, 1.0), &mut b, &stop, |_, _| {
            reads += 1;
            stop.set();
        })
        .unwrap_err();
        assert_eq!((e.kind(), reads, b.used()), (ErrorKind::Cancelled, 1, 256));
        for r in [
            width(&dense, &mut b, &stop).map(|_| ()),
            boxed(&dense, &all, &mut b, &stop).map(|_| ()),
        ] {
            assert_eq!(r.unwrap_err().kind(), ErrorKind::Cancelled);
        }
        assert_eq!(b.used(), 256);
    }
}
