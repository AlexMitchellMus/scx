// Written for solidcorex. Apache-2.0.
//! A NURBS edge read in its face's plane as the one segment it is (`edge_segment`, the pin's
//! `prism::read::read_pieces` with `line_span`, `circle_span`, `arc` and `free_form`; brepmake3
//! slice 2). Ported from the pin's `prism/tests.rs`: `a_piece_made_a_curve_reads_back_as_itself`
//! (line, arc and cubic), `a_short_piece_of_a_large_polynomial_spline_stays_free_form` (#22818),
//! `a_curve_near_a_circle_is_not_an_arc_ending_off_it` and `discontinuous_splines_are_not_read`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Segment, edge_segment};

const ZONE: f64 = 1e-5;

fn xy(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn nurbs(degree: usize, knots: Vec<f64>, points: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> Curve {
    let k = KnotVector::new(degree, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, w).unwrap()))
}

fn whole(c: &Curve) -> Extent1d {
    let Curve::Nurbs(n) = c else { panic!() };
    n.domain()
}

/// The curve read from its points at the ends of `over`, in the plane z = 3.
fn read(c: &Curve, over: Extent1d) -> Option<Segment> {
    let f = xy(3.0);
    let at = |t: f64| {
        let q = c.point(t);
        p(q.x, q.y)
    };
    edge_segment(c, over, &f, [at(over.min()), at(over.max())], ZONE)
}

/// The quarter of the circle of radius 2 about (1, 1) from (3, 1) to (1, 3), as the
/// rational quadratic it is.
fn quarter() -> Curve {
    nurbs(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![[3., 1., 3.], [3., 3., 3.], [1., 3., 3.]],
        Some(vec![1., FRAC_1_SQRT_2, 1.]),
    )
}

#[test]
fn a_degree_one_nurbs_and_a_straight_cubic_read_as_their_line() {
    let line = nurbs(
        1,
        vec![0., 0., 2., 2.],
        vec![[1., 2., 3.], [5., -1., 3.]],
        None,
    );
    assert_eq!(
        read(&line, whole(&line)),
        Some(Segment::line(p(1., 2.), p(5., -1.)))
    );
    // a cubic whose inner points lie on the chord, unevenly
    let cubic = nurbs(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![[0., 0., 3.], [1., 1., 3.], [3., 3., 3.], [4., 4., 3.]],
        None,
    );
    assert_eq!(
        read(&cubic, whole(&cubic)),
        Some(Segment::line(p(0., 0.), p(4., 4.)))
    );
    // over part of it
    let half = Extent1d::new(0.0, 0.5).unwrap();
    let Some(Segment::Line { start, end }) = read(&cubic, half) else {
        panic!()
    };
    assert_eq!(start, p(0., 0.));
    assert!(end.distance(p(2., 2.)) < 1e-12, "{end:?}");
}

#[test]
fn a_rational_quarter_circle_reads_as_its_arc_either_way() {
    let c = quarter();
    let Some(Segment::Arc {
        centre,
        start,
        end,
        sense,
    }) = read(&c, whole(&c))
    else {
        panic!()
    };
    assert!(centre.distance(p(1., 1.)) < 1e-9, "{centre:?}");
    assert_eq!((start, end, sense), (p(3., 1.), p(1., 3.), Sense::Forward));
    // the same quarter written the other way round turns clockwise
    let back = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![[1., 3., 3.], [3., 3., 3.], [3., 1., 3.]],
        Some(vec![1., FRAC_1_SQRT_2, 1.]),
    );
    let Some(Segment::Arc { sense, .. }) = read(&back, whole(&back)) else {
        panic!()
    };
    assert_eq!(sense, Sense::Reversed);
}

#[test]
fn a_whole_rational_circle_reads_as_the_circle() {
    let pts = [
        [2., 0.],
        [2., 2.],
        [0., 2.],
        [-2., 2.],
        [-2., 0.],
        [-2., -2.],
        [0., -2.],
        [2., -2.],
        [2., 0.],
    ];
    let w = (0..9)
        .map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
        .collect();
    let c = nurbs(
        2,
        vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.],
        pts.iter().map(|&[x, y]| [x, y, 3.0]).collect(),
        Some(w),
    );
    let Some(Segment::Circle {
        centre,
        radius,
        sense,
    }) = read(&c, whole(&c))
    else {
        panic!("{:?}", read(&c, whole(&c)))
    };
    assert!(centre.distance(p(0., 0.)) < 1e-9 && (radius - 2.0).abs() < 1e-9);
    assert_eq!(sense, Sense::Forward);
}

#[test]
fn a_polynomial_span_reads_as_the_cubic_it_is() {
    let pts = vec![[0., 0., 3.], [1., 2., 3.], [3., 2., 3.], [4., 0., 3.]];
    let c = nurbs(3, vec![0., 0., 0., 0., 1., 1., 1., 1.], pts, None);
    assert_eq!(
        read(&c, whole(&c)),
        Some(Segment::cubic(p(0., 0.), p(1., 2.), p(3., 2.), p(4., 0.)))
    );
    // a quadratic near a circle (a parabola) is raised exactly to its cubic, never an arc,
    // and ends where it does
    let parabola = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![[0., 0., 3.], [2., 0., 3.], [2., 0.2, 3.]],
        None,
    );
    let Some(Segment::Cubic { start, c1, c2, end }) = read(&parabola, whole(&parabola)) else {
        panic!()
    };
    assert_eq!((start, end), (p(0., 0.), p(2., 0.2)));
    assert!(c1.distance(p(4. / 3., 0.)) < 1e-12 && c2.distance(p(2., 0.2 / 3.)) < 1e-12);
}

/// #22818: a 2.9 mm piece at the flattest spot of a large polynomial cubic bends about
/// 4e-4 off its chord, above the zone: it stays the cubic it is, never flattened to a line
/// or read as an arc.
#[test]
fn a_short_piece_of_a_large_polynomial_spline_stays_free_form() {
    let r = 3553.0_f64;
    let half = 1.45_f64;
    let sag = half * half / (2.0 * r);
    let pts = vec![
        [-half, 720.0 - sag, 3.0],
        [-half / 3.0, 720.0 + sag / 3.0, 3.0],
        [half / 3.0, 720.0 + sag / 3.0, 3.0],
        [half, 720.0 - sag, 3.0],
    ];
    let c = nurbs(3, vec![0., 0., 0., 0., 1., 1., 1., 1.], pts, None);
    assert!(matches!(read(&c, whole(&c)), Some(Segment::Cubic { .. })));
}

#[test]
fn what_is_not_one_segment_is_not_read() {
    // two cubic spans that are no line
    let c = nurbs(
        3,
        vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.],
        vec![
            [0., 0., 3.],
            [1., 2., 3.],
            [2., -2., 3.],
            [3., 2., 3.],
            [4., 0., 3.],
        ],
        None,
    );
    assert_eq!(read(&c, whole(&c)), None);
    // a rational quadratic that is no circle (an ellipse's quarter)
    let e = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![[3., 0., 3.], [3., 1., 3.], [0., 1., 3.]],
        Some(vec![1., FRAC_1_SQRT_2, 1.]),
    );
    assert_eq!(read(&e, whole(&e)), None);
    // out of the plane by more than the zone
    let tilted = nurbs(
        1,
        vec![0., 0., 1., 1.],
        vec![[0., 0., 3.], [1., 0., 3.0 + 3.0 * ZONE]],
        None,
    );
    assert_eq!(read(&tilted, whole(&tilted)), None);
    // ends given off the curve by more than the zone
    let q = quarter();
    let f = xy(3.0);
    assert_eq!(
        edge_segment(&q, whole(&q), &f, [p(3. + 2. * ZONE, 1.), p(1., 3.)], ZONE),
        None
    );
}
