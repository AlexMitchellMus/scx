// Written for solidcorex. Apache-2.0.
//! [`smooth_pieces`] (PF1639): a space curve followed by proved cubic pieces. The pin's
//! `develop/hermite.rs` tests (`a_quarter_circle_is_followed_by_cubic_pieces_within_their_bound`,
//! `a_pieces_slack_is_the_rounding_of_reading_it`) against their worked figures, the kinds scx
//! holds that the pin's record did not (parabola, hyperbola) against closed forms, and the
//! refusals.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Hyperbola, Line, Parabola};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_sheetmetal::hermite::{
    ROUNDING, SmoothError, cubic, fourth, nodes, remainder, smooth_pieces,
};

fn span(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn frame(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The quarter of the unit circle as its rational quadratic, (1, 0) and (0, 1) of weight 1
/// and (1, 1) of weight √½ between.
fn quarter() -> Curve {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let n = NurbsCurve::new(knots, points, Some(vec![1.0, FRAC_1_SQRT_2, 1.0])).unwrap();
    Curve::Nurbs(Arc::new(n))
}

/// Pin `a_quarter_circle_is_followed_by_cubic_pieces_within_their_bound`: its one Bézier
/// piece's rates are 4.11882, 12.2289, 50.865 and 290.12 (the pin's worked figures); carried
/// rigidly, a piece over h = 1/32 lies within 7.21e-7, and 1/16 is over 1e-5, so 32 pieces
/// follow it within 1e-5, each checked at seven points against the curve and the circle.
#[test]
fn a_quarter_circle_is_followed_by_cubic_pieces_within_their_bound() {
    let s = FRAC_1_SQRT_2;
    let pieces = smooth_pieces(&quarter(), span(0.0, 1.0)).unwrap();
    let [piece] = pieces.as_slice() else {
        panic!("one Bézier piece: {pieces:?}")
    };
    let rates = piece.rates();
    for (got, want) in rates.iter().zip([4.11882, 12.2289, 50.865, 290.12]) {
        assert!((got - want).abs() < 1e-4 * want, "{rates:?}");
    }
    let f4 = fourth(rates, [1.0, 0.0, 0.0, 0.0]);
    let bound = remainder(1.0 / 32.0, f4);
    assert!(
        (bound - 7.21e-7).abs() < 1e-9 && remainder(1.0 / 16.0, f4) > 1e-5,
        "{bound}"
    );
    let ts = nodes(|t0, t1| Some(remainder(t1 - t0, f4)), 1, 1e-5)
        .unwrap()
        .params;
    assert_eq!(ts.len(), 33, "{ts:?}");
    let exact = |t: f64| {
        let (u, v) = ((1.0 - t) * (1.0 - t), t * t);
        let m = 2.0 * t * (1.0 - t) * s;
        Point2::new((u + m) / (u + m + v), (m + v) / (u + m + v))
    };
    for w in ts.windows(2) {
        let [t0, t1] = [w[0], w[1]];
        let ((p0, d0), (p3, d3)) = (piece.at(t0).unwrap(), piece.at(t1).unwrap());
        let flat = |p: Point3| Point2::new(p.x, p.y);
        let seg = cubic(
            flat(p0),
            scx_num::vector2d::Vec2::new(d0.x, d0.y),
            flat(p3),
            scx_num::vector2d::Vec2::new(d3.x, d3.y),
            t1 - t0,
        );
        assert!(matches!(seg, Segment::Cubic { .. }));
        for i in 1..8 {
            let u = f64::from(i) / 8.0;
            let q = seg.point_at(u);
            let off = q.distance(exact(t0 + u * (t1 - t0)));
            let r = q.to_vec().length();
            assert!(
                off <= bound && (r - 1.0).abs() <= bound,
                "at {t0} + {u}: {off}, {r}"
            );
        }
    }
}

/// Pin `a_pieces_slack_is_the_rounding_of_reading_it`: the line from (1, 2, 2) to (4, 6, 2)
/// over t from 0 to 1, 8 ROUNDING; the circle of radius 2 about (0, 3, 4), rates 2 and
/// 7 ROUNDING; the quarter circle's one Bézier piece of degree 2, 10 ROUNDING (2 + √2).
#[test]
fn a_pieces_slack_is_the_rounding_of_reading_it() {
    let near = |got: f64, want: f64| (got - want).abs() <= 1e-9 * want;
    let line =
        Curve::Line(Line::new(Point3::new(1.0, 2.0, 2.0), Vec3::new(3.0, 4.0, 0.0)).unwrap());
    let pieces = smooth_pieces(&line, span(0.0, 1.0)).unwrap();
    let [piece] = pieces.as_slice() else {
        panic!("one piece: {pieces:?}")
    };
    assert!(near(piece.slack(), 8.0 * ROUNDING), "{}", piece.slack());
    let circle = Curve::Circle(
        Circle::new(
            frame(Point3::new(0.0, 3.0, 4.0)),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let pieces = smooth_pieces(&circle, span(0.0, 1.0)).unwrap();
    let [piece] = pieces.as_slice() else {
        panic!("one piece: {pieces:?}")
    };
    assert!(near(piece.rates()[0], 2.0), "{:?}", piece.rates());
    assert!(near(piece.slack(), 7.0 * ROUNDING), "{}", piece.slack());
    let pieces = smooth_pieces(&quarter(), span(0.0, 1.0)).unwrap();
    let [piece] = pieces.as_slice() else {
        panic!("one piece: {pieces:?}")
    };
    let want = 10.0 * ROUNDING * (2.0 + SQRT_2);
    assert!(
        (piece.slack() - want).abs() <= 1e-3 * want,
        "{} {want}",
        piece.slack()
    );
}

/// A cubic with an interior knot is cut there, each piece read at its own points and rates
/// against the curve; the rates bound a finite-difference reading of the derivatives.
#[test]
fn a_spline_is_cut_at_its_knots_and_read_on_each_piece() {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [1.0, 2.0, 0.0],
        [2.0, -1.0, 1.0],
        [3.0, 1.0, 0.0],
        [4.0, 0.0, 2.0],
    ];
    let n = NurbsCurve::new(knots, points, None).unwrap();
    let curve = Curve::Nurbs(Arc::new(n));
    let pieces = smooth_pieces(&curve, span(0.25, 0.75)).unwrap();
    assert_eq!(pieces.len(), 2);
    assert_eq!(pieces[0].span(), span(0.25, 0.5));
    assert_eq!(pieces[1].span(), span(0.5, 0.75));
    for p in &pieces {
        for i in 0..=8 {
            let t = p.span().evaluate(f64::from(i) / 8.0);
            let (at, d) = p.at(t).unwrap();
            let want = curve.point(t);
            assert!(at.distance(want) <= 1e-12, "{t}: {at:?} {want:?}");
            let h = 1e-6;
            let fd = (curve.point(t + h) - curve.point(t - h)) / (2.0 * h);
            assert!((d - fd).length() <= 1e-6 * (1.0 + fd.length()), "{t}");
            assert!(d.length() <= p.rates()[0], "{t}");
        }
    }
}

/// Parabola and hyperbola (kinds scx holds; the pin's record held them as splines): points
/// and rates from the closed forms, and the rate bounds hold along the span.
#[test]
fn open_conics_are_one_piece_each_within_their_rates() {
    let f = frame(Point3::new(1.0, 2.0, 3.0));
    let parabola = Curve::Parabola(Parabola::new(f, Length::from_mm(0.5), Sense::Forward).unwrap());
    let hyperbola = Curve::Hyperbola(
        Hyperbola::new(
            f,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Reversed,
        )
        .unwrap(),
    );
    for c in [&parabola, &hyperbola] {
        let pieces = smooth_pieces(c, span(-1.5, 0.75)).unwrap();
        let [p] = pieces.as_slice() else {
            panic!("one piece: {pieces:?}")
        };
        for i in 0..=16 {
            let t = p.span().evaluate(f64::from(i) / 16.0);
            let (at, d) = p.at(t).unwrap();
            assert!(at.distance(c.point(t)) <= 1e-12, "{t}");
            let h = 1e-6;
            let fd = (c.point(t + h) - c.point(t - h)) / (2.0 * h);
            assert!((d - fd).length() <= 1e-6 * (1.0 + fd.length()), "{t}");
            assert!(d.length() <= p.rates()[0], "{t}");
            let h2 = 1e-4;
            let fd2 = ((c.point(t + h2) - c.point(t)) - (c.point(t) - c.point(t - h2))) / (h2 * h2);
            assert!(fd2.length() <= p.rates()[1] * (1.0 + 1e-3), "{t}");
        }
    }
}

/// An empty span, and a span past a spline's domain, are refused.
#[test]
fn an_empty_span_and_one_past_the_spline_are_refused() {
    let line =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    assert_eq!(
        smooth_pieces(&line, span(0.5, 0.5)).unwrap_err(),
        SmoothError::Span
    );
    assert_eq!(
        smooth_pieces(&quarter(), span(-0.5, 1.0)).unwrap_err(),
        SmoothError::Uncovered
    );
    assert_eq!(
        smooth_pieces(&quarter(), span(0.0, 1.5)).unwrap_err(),
        SmoothError::Uncovered
    );
}
