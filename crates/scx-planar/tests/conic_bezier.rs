// Written for solidcorex. Apache-2.0.
//! A hyperbola's arc, a parabola and a polynomial span past degree 3 read in a face's plane
//! (area-sweep-surf3 slice 2): the pin's `prism::read::free_form`, which reads a rational
//! quadratic span of any middle weight as its `Seg2::Conic` and a polynomial span up to its
//! `MAX_BEZIER_DEGREE` as its `Seg2::Bezier`. scx reads a middle weight past 1 as
//! [`Segment::Hyperbola`], a weight of 1 as the parabola's [`Segment::Cubic`], and a span of
//! degree 4 or more as [`Segment::Bezier`]; regions bounded by them have their exact area.
//! The pin has no test for these reads.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment, edge_segment, edge_segments};

const ZONE: f64 = 1e-5;

fn xy() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn nurbs(degree: usize, knots: Vec<f64>, points: &[[f64; 2]], w: Option<Vec<f64>>) -> Curve {
    let k = KnotVector::new(degree, knots).unwrap();
    let pts = points.iter().map(|q| [q[0], q[1], 3.0]).collect();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, w).unwrap()))
}

fn bezier_knots(n: usize) -> Vec<f64> {
    [vec![0.0; n + 1], vec![1.0; n + 1]].concat()
}

fn whole(c: &Curve) -> Extent1d {
    let Curve::Nurbs(n) = c else { panic!() };
    n.domain()
}

fn at(c: &Curve, t: f64) -> Point2 {
    let q = c.point(t);
    p(q.x, q.y)
}

fn read(c: &Curve) -> Option<Segment> {
    let over = whole(c);
    edge_segment(c, over, &xy(), [at(c, over.min()), at(c, over.max())], ZONE)
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

/// Half the integral of `x y' - y x'` along `c` over `[0, 1]` by Simpson's rule, the
/// derivative by central differences of the curve's own points.
fn green(c: &Curve) -> f64 {
    let n = 4000;
    let h = 1.0 / f64::from(n);
    let f = |t: f64| {
        let q = at(c, t);
        let e = 1e-6;
        let (a, b) = (at(c, (t - e).max(0.0)), at(c, (t + e).min(1.0)));
        let d = (b - a) * (1.0 / ((t + e).min(1.0) - (t - e).max(0.0)));
        q.x * d.y - q.y * d.x
    };
    let mut sum = f(0.0) + f(1.0);
    for i in 1..n {
        let t = f64::from(i) * h;
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(t);
    }
    0.5 * sum * h / 3.0
}

fn hyperbola_curve() -> Curve {
    nurbs(
        2,
        bezier_knots(2),
        &[[3., 0.], [3., 1.], [0., 1.]],
        Some(vec![1., 2.0, 1.]),
    )
}

#[test]
fn a_rational_quadratic_past_weight_one_reads_as_its_hyperbola_arc() {
    let c = hyperbola_curve();
    let s = read(&c).expect("a hyperbola's arc");
    assert_eq!(
        s,
        Segment::Hyperbola {
            start: p(3., 0.),
            apex: p(3., 1.),
            end: p(0., 1.),
            weight: 2.0,
        }
    );
    // the same parametrisation as the curve (its end weights are 1)
    for t in [0.0, 0.1, 0.25, 0.5, 0.8, 1.0] {
        assert!(s.point_at(t).distance(at(&c, t)) < 1e-12, "{t}");
    }
    // and reversed it runs back along the same points
    let r = s.reversed();
    assert!(r.point_at(0.3).distance(s.point_at(0.7)) < 1e-12);
    // a weight at or below 1 is no hyperbola
    assert_eq!(
        Segment::hyperbola(p(0., 0.), p(1., 1.), p(2., 0.), 1.0),
        None
    );
}

#[test]
fn a_region_bounded_by_a_hyperbola_arc_has_its_exact_area() {
    let c = hyperbola_curve();
    let s = read(&c).unwrap();
    let outer = vec![
        s,
        Segment::line(p(0., 1.), p(0., 0.)),
        Segment::line(p(0., 0.), p(3., 0.)),
    ];
    let r = Region::new(outer, vec![], res()).unwrap();
    // the lines along the axes add nothing to Green's integral
    let want = green(&c);
    assert!((r.area() - want).abs() < 1e-8, "{} vs {want}", r.area());
    // between the triangle under the chord and the control triangle
    assert!(r.area() > 1.5 && r.area() < 3.0);
    // a weight just past 1 (the closed form cancels there): a parabola's area to first order
    for w in [1.0 + 1e-9, 1.0 + 1e-6, 1.004, 1.006] {
        let c = nurbs(
            2,
            bezier_knots(2),
            &[[3., 0.], [3., 1.], [0., 1.]],
            Some(vec![1., w, 1.]),
        );
        let s = read(&c).unwrap();
        assert!(matches!(s, Segment::Hyperbola { .. }), "{s:?}");
        let outer = vec![
            s,
            Segment::line(p(0., 1.), p(0., 0.)),
            Segment::line(p(0., 0.), p(3., 0.)),
        ];
        let r = Region::new(outer, vec![], res()).unwrap();
        let want = green(&c);
        assert!(
            (r.area() - want).abs() < 1e-8,
            "{w}: {} vs {want}",
            r.area()
        );
    }
}

#[test]
fn a_rational_quadratic_of_weight_one_reads_as_its_parabola_cubic() {
    // the parabola y = 2x - x^2 with weights (1, 2, 4): middle weight over the ends' mean 1
    let c = nurbs(
        2,
        bezier_knots(2),
        &[[0., 0.], [1., 2.], [2., 0.]],
        Some(vec![1., 2., 4.]),
    );
    let s = read(&c).expect("a parabola");
    let Segment::Cubic { start, end, .. } = s else {
        panic!("{s:?}")
    };
    assert_eq!((start, end), (p(0., 0.), p(2., 0.)));
    for t in [0.1, 0.3, 0.5, 0.7, 0.9] {
        let q = s.point_at(t);
        assert!((q.y - (2.0 * q.x - q.x * q.x)).abs() < 1e-12, "{t}");
    }
}

fn quintic() -> Curve {
    nurbs(
        5,
        bezier_knots(5),
        &[[0., 0.], [1., 2.], [2., 3.], [3., 3.], [4., 2.], [5., 0.]],
        None,
    )
}

#[test]
fn a_polynomial_span_past_degree_three_reads_as_its_bezier() {
    let c = quintic();
    let s = read(&c).expect("a Bezier");
    let Segment::Bezier(b) = s else {
        panic!("{s:?}")
    };
    assert_eq!(b.degree(), 5);
    for t in [0.0, 0.2, 0.5, 0.9, 1.0] {
        assert!(s.point_at(t).distance(at(&c, t)) < 1e-12, "{t}");
    }
    // one form per curve: four control points or fewer are a cubic, never a Bezier
    assert_eq!(
        Segment::bezier(&[p(0., 0.), p(1., 1.), p(2., 1.), p(3., 0.)]),
        None
    );
}

#[test]
fn a_region_bounded_by_a_bezier_has_its_exact_area() {
    let c = quintic();
    let s = read(&c).unwrap();
    let outer = vec![Segment::line(p(0., 0.), p(5., 0.)), s.reversed()];
    let r = Region::new(outer, vec![], res()).unwrap();
    // Green's integral along the curve runs clockwise here; the line along y = 0 adds nothing
    let want = -green(&c);
    assert!((r.area() - want).abs() < 1e-8, "{} vs {want}", r.area());
}

#[test]
fn polynomial_spans_past_degree_three_read_one_by_one() {
    let c = nurbs(
        4,
        vec![0., 0., 0., 0., 0., 0.5, 1., 1., 1., 1., 1.],
        &[[0., 0.], [1., 2.], [2., 3.], [3., 1.], [4., 2.], [5., 0.]],
        None,
    );
    let over = whole(&c);
    let read = edge_segments(&c, over, &xy(), [at(&c, 0.0), at(&c, 1.0)], ZONE).unwrap();
    assert!(
        read.retried.is_some(),
        "a read span by span is the pin's retry"
    );
    let [first, second] = read.segments.as_slice() else {
        panic!("{:?}", read.segments)
    };
    assert!(matches!(first, Segment::Bezier(_)) && matches!(second, Segment::Bezier(_)));
    assert_eq!(first.end(), second.start());
    for t in [0.0, 0.3, 0.7, 1.0] {
        assert!(first.point_at(t).distance(at(&c, 0.5 * t)) < 1e-12, "{t}");
        assert!(
            second.point_at(t).distance(at(&c, 0.5 + 0.5 * t)) < 1e-12,
            "{t}"
        );
    }
}
