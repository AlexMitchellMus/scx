// Written for solidcorex. Apache-2.0.
//! A NURBS edge read in its face's plane as the one segment it is (`edge_segment`, the pin's
//! `prism::read::read_pieces` with `line_span`, `circle_span`, `arc` and `free_form`; brepmake3
//! slice 2). Ported from the pin's `prism/tests.rs`: `a_piece_made_a_curve_reads_back_as_itself`
//! (line, arc and cubic), `a_short_piece_of_a_large_polynomial_spline_stays_free_form` (#22818),
//! `a_curve_near_a_circle_is_not_an_arc_ending_off_it` and `discontinuous_splines_are_not_read`.
//! `edge_segments` (area-sweep-surf1 slice 2) reads a polynomial curve of several spans span by
//! span, the pin's `read_pieces` with `each_span`: the two-span half of the pin's
//! `a_short_piece_of_a_large_polynomial_spline_stays_free_form`. A rational quadratic span that
//! is no circle reads as its ellipse arc (area-sweep-surf2 slice 1, the pin's `free_form`
//! conic); a rational cubic stays unread. A hyperbola's arc, a parabola and a span past
//! degree 3 read too (area-sweep-surf3 slice 2, `tests/conic_bezier.rs`).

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
use scx_planar::{Segment, edge_segment, edge_segments};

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
        ..
    }) = read(&c, whole(&c))
    else {
        panic!("{:?}", read(&c, whole(&c)))
    };
    assert!(centre.distance(p(0., 0.)) < 1e-9 && (radius - 2.0).abs() < 1e-9);
    assert_eq!(sense, Sense::Forward);
}

/// PF1373: a whole circle read from an edge starts at the edge's vertex, not at angle 0: the
/// rational circle begun a quarter turn round, at `(0, 2)`, reads as the circle seamed there.
#[test]
fn a_whole_circle_starts_where_its_edge_does() {
    let pts = [
        [0., 2.],
        [-2., 2.],
        [-2., 0.],
        [-2., -2.],
        [0., -2.],
        [2., -2.],
        [2., 0.],
        [2., 2.],
        [0., 2.],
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
    let got = read(&c, whole(&c)).unwrap();
    assert!(matches!(got, Segment::Circle { .. }), "{got:?}");
    assert!(got.start().distance(p(0., 2.)) < 1e-12, "{got:?}");
    assert!(got.point_at(0.25).distance(p(-2., 0.)) < 1e-9, "{got:?}");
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
    // a rational cubic that is no circle
    let rc = nurbs(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![[0., 0., 3.], [1., 2., 3.], [3., 2., 3.], [4., 0., 3.]],
        Some(vec![1., 0.5, 2.0, 1.]),
    );
    assert_eq!(read(&rc, whole(&rc)), None);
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

/// `c` read span by span from its points at the ends of `over`, in the plane z = 3.
fn read_spans(c: &Curve, over: Extent1d) -> Option<Vec<Segment>> {
    let at = |t: f64| {
        let q = c.point(t);
        p(q.x, q.y)
    };
    edge_segments(c, over, &xy(3.0), [at(over.min()), at(over.max())], ZONE)
}

/// The Bezier `[a, b, c, d]` at `t`.
fn bez(s: &Segment, t: f64) -> Point2 {
    let Segment::Cubic { start, c1, c2, end } = *s else {
        panic!("{s:?}")
    };
    let u = 1.0 - t;
    let w = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
    p(
        w[0] * start.x + w[1] * c1.x + w[2] * c2.x + w[3] * end.x,
        w[0] * start.y + w[1] * c1.y + w[2] * c2.y + w[3] * end.y,
    )
}

/// One span is the one segment `edge_segment` reads; a curve that is a line is one line.
#[test]
fn one_span_reads_as_edge_segment_reads_it() {
    let pts = vec![[0., 0., 3.], [1., 2., 3.], [3., 2., 3.], [4., 0., 3.]];
    let c = nurbs(3, vec![0., 0., 0., 0., 1., 1., 1., 1.], pts, None);
    assert_eq!(
        read_spans(&c, whole(&c)),
        read(&c, whole(&c)).map(|s| vec![s])
    );
    let q = quarter();
    assert_eq!(
        read_spans(&q, whole(&q)),
        read(&q, whole(&q)).map(|s| vec![s])
    );
}

/// PF1207: the span count chooses the route up front. An edge of several spans that is one
/// line, or one circle's arc, as a whole reads as that one segment and is never read span by
/// span (the pin's `line_span` over every span and `proved` come before `span_by_span`).
#[test]
fn several_spans_that_are_one_line_or_arc_read_as_it() {
    let q = |x: f64, y: f64| [x, y, 3.0];
    let line = nurbs(
        2,
        vec![0., 0., 0., 0.3, 0.6, 1., 1., 1.],
        vec![q(0., 0.), q(1., 0.), q(2., 0.), q(3., 0.), q(4., 0.)],
        None,
    );
    assert_eq!(
        read_spans(&line, whole(&line)),
        Some(vec![Segment::line(p(0., 0.), p(4., 0.))])
    );
    // the half circle about (0, 0) of radius 2, two rational quadratic spans
    let w = FRAC_1_SQRT_2;
    let half = nurbs(
        2,
        vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.],
        vec![q(2., 0.), q(2., 2.), q(0., 2.), q(-2., 2.), q(-2., 0.)],
        Some(vec![1., w, 1., w, 1.]),
    );
    let got = read_spans(&half, whole(&half)).unwrap();
    let [Segment::Arc { .. }] = got.as_slice() else {
        panic!("{got:?}")
    };
    assert_eq!(got[0].start(), p(2., 0.));
    assert_eq!(got[0].end(), p(-2., 0.));
    assert!(got[0].point_at(0.5).distance(p(0., 2.)) < 1e-12);
}

/// The pin's two-span #22818 piece (`a_short_piece_of_a_large_polynomial_spline_stays_free_form`
/// with `each_span`): the 2.9 mm cubic split exactly at its middle `(0, 720)` reads as two
/// cubics meeting there, each the half it is (the de Casteljau halves), either way along.
#[test]
fn two_polynomial_spans_read_as_two_cubics() {
    let r = 3553.0_f64;
    let half = 1.45_f64;
    let sag = half * half / (2.0 * r);
    let q = |x: f64, y: f64| [x, y, 3.0];
    let pts = vec![
        q(-half, 720.0 - sag),
        q(-2.0 * half / 3.0, 720.0 - sag / 3.0),
        q(-half / 3.0, 720.0),
        q(0.0, 720.0),
        q(half / 3.0, 720.0),
        q(2.0 * half / 3.0, 720.0 - sag / 3.0),
        q(half, 720.0 - sag),
    ];
    let knots = vec![0., 0., 0., 0., 0.5, 0.5, 0.5, 1., 1., 1., 1.];
    let c = nurbs(3, knots, pts, None);
    assert_eq!(read(&c, whole(&c)), None, "no one segment");
    let two = read_spans(&c, whole(&c)).unwrap();
    assert_eq!(two.len(), 2, "{two:?}");
    assert!(two.iter().all(|s| matches!(s, Segment::Cubic { .. })));
    assert_eq!(two[0].end(), p(0.0, 720.0));
    assert_eq!(two[1].start(), p(0.0, 720.0));
    for (k, s) in two.iter().enumerate() {
        for t in [0.25, 0.5, 0.75] {
            let at = c.point(0.5 * (k as f64 + t));
            assert!(bez(s, t).distance(p(at.x, at.y)) < 1e-12, "span {k} at {t}");
        }
    }
}

/// Spans of a cubic with a simple knot are its Bezier spans exactly: each read cubic is the
/// curve over its knot span (the curve at `t / 2` is the first cubic at `t`); a straight
/// span among them is its line, and a degree-1 polyline is its lines.
#[test]
fn several_spans_read_one_by_one() {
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
    let two = read_spans(&c, whole(&c)).unwrap();
    assert_eq!(two.len(), 2);
    for (k, s) in two.iter().enumerate() {
        for t in [0.0, 0.3, 0.6, 1.0] {
            let at = c.point(0.5 * (k as f64 + t));
            assert!(bez(s, t).distance(p(at.x, at.y)) < 1e-12, "span {k} at {t}");
        }
    }
    // a cubic span along its chord between two bent ones: line in the middle
    let mixed = nurbs(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 3., 3., 3., 3.],
        vec![
            [0., 0., 3.],
            [0., 1., 3.],
            [1., 2., 3.],
            [2., 2., 3.],
            [3., 2., 3.],
            [4., 2., 3.],
            [5., 2., 3.],
            [6., 1., 3.],
            [6., 0., 3.],
            [5., -1., 3.],
        ],
        None,
    );
    let segs = read_spans(&mixed, whole(&mixed)).unwrap();
    assert!(
        matches!(
            segs.as_slice(),
            [
                Segment::Cubic { .. },
                Segment::Line { .. },
                Segment::Cubic { .. }
            ]
        ),
        "{segs:?}"
    );
    assert_eq!(segs[1], Segment::line(p(2., 2.), p(5., 2.)));
    let poly = nurbs(
        1,
        vec![0., 0., 1., 2., 2.],
        vec![[0., 0., 3.], [2., 0., 3.], [2., 1., 3.]],
        None,
    );
    assert_eq!(
        read_spans(&poly, whole(&poly)),
        Some(vec![
            Segment::line(p(0., 0.), p(2., 0.)),
            Segment::line(p(2., 0.), p(2., 1.))
        ])
    );
}

/// Not read span by span: a rational curve of several spans that is no circle, a span whose
/// ends meet round a loop, and a curve out of the plane.
#[test]
fn what_spans_do_not_read_is_not_read() {
    let looped = nurbs(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 2.],
        vec![
            [0., 0., 3.],
            [1., 0., 3.],
            [2., 0., 3.],
            [3., 0., 3.],
            [4., 1., 3.],
            [2., 1., 3.],
            [3., 0., 3.],
        ],
        None,
    );
    assert_eq!(read_spans(&looped, whole(&looped)), None);
    let tilted = nurbs(
        1,
        vec![0., 0., 1., 2., 2.],
        vec![[0., 0., 3.], [1., 0., 3.], [1., 1., 3.0 + 3.0 * ZONE]],
        None,
    );
    assert_eq!(read_spans(&tilted, whole(&tilted)), None);
}

/// The ellipse `x^2 / 9 + y^2 = 1` at a point: zero on it.
fn on_ellipse(q: Point2) -> f64 {
    q.x * q.x / 9.0 + q.y * q.y - 1.0
}

/// The pin's `free_form` reads one rational quadratic span as its `Seg2::Conic`; scx reads one
/// with a middle weight under 1 as the arc of the ellipse it is (`Segment::Ellipse`), either
/// way along: the quarter of `x^2 / 9 + y^2 = 1` from (3, 0) to (0, 1).
#[test]
fn a_rational_quadratic_that_is_no_circle_reads_as_its_ellipse_arc() {
    let e = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![[3., 0., 3.], [3., 1., 3.], [0., 1., 3.]],
        Some(vec![1., FRAC_1_SQRT_2, 1.]),
    );
    let s = read(&e, whole(&e)).expect("an ellipse arc");
    let Segment::Ellipse {
        centre,
        ratio,
        start,
        end,
        sense,
        ..
    } = s
    else {
        panic!("{s:?}")
    };
    assert!(centre.distance(p(0., 0.)) < 1e-12, "{s:?}");
    assert!(
        (ratio - 3.0).abs() < 1e-12 || (ratio - 1.0 / 3.0).abs() < 1e-12,
        "{s:?}"
    );
    assert_eq!((start, end), (p(3., 0.), p(0., 1.)));
    assert_eq!(sense, Sense::Forward);
    for t in [0.1, 0.25, 0.5, 0.75, 0.9] {
        let q = s.point_at(t);
        assert!(on_ellipse(q).abs() < 1e-12, "{t}: {q:?}");
        assert!(q.x > 0.0 && q.y > 0.0, "{t}: {q:?}");
    }
    // the same span with its weights scaled (unnormalised ends) is the same arc
    let scaled = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![[3., 0., 3.], [3., 1., 3.], [0., 1., 3.]],
        Some(vec![2., 2.0 * FRAC_1_SQRT_2, 2.]),
    );
    assert_eq!(read(&scaled, whole(&scaled)), Some(s));
    // read from its other end the arc runs clockwise
    let back = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![[0., 1., 3.], [3., 1., 3.], [3., 0., 3.]],
        Some(vec![1., FRAC_1_SQRT_2, 1.]),
    );
    let b = read(&back, whole(&back)).expect("an ellipse arc");
    assert!(
        matches!(
            b,
            Segment::Ellipse {
                sense: Sense::Reversed,
                ..
            }
        ),
        "{b:?}"
    );
    assert_eq!((b.start(), b.end()), (p(0., 1.), p(3., 0.)));
    assert_eq!(read_spans(&e, whole(&e)), Some(vec![s]));
}

/// The pin's `span_by_span` reads each rational span by `free_form`: two quarters of
/// `x^2 / 9 + y^2 = 1` (its upper half) read as two ellipse arcs meeting at (0, 1).
#[test]
fn rational_quadratic_spans_read_as_ellipse_arcs() {
    let e = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 2., 2., 2.],
        vec![
            [3., 0., 3.],
            [3., 1., 3.],
            [0., 1., 3.],
            [-3., 1., 3.],
            [-3., 0., 3.],
        ],
        Some(vec![1., FRAC_1_SQRT_2, 1., FRAC_1_SQRT_2, 1.]),
    );
    assert_eq!(read(&e, whole(&e)), None, "no one segment");
    let two = read_spans(&e, whole(&e)).expect("two ellipse arcs");
    assert_eq!(two.len(), 2, "{two:?}");
    assert_eq!(two[0].start(), p(3., 0.));
    assert_eq!(two[0].end(), p(0., 1.));
    assert_eq!(two[1].start(), p(0., 1.));
    assert_eq!(two[1].end(), p(-3., 0.));
    for (k, s) in two.iter().enumerate() {
        assert!(
            matches!(
                s,
                Segment::Ellipse {
                    sense: Sense::Forward,
                    ..
                }
            ),
            "{s:?}"
        );
        for t in [0.25, 0.5, 0.75] {
            let q = s.point_at(t);
            assert!(on_ellipse(q).abs() < 1e-12, "span {k} at {t}: {q:?}");
            assert!(
                q.y > 0.0 && (q.x > 0.0) == (k == 0),
                "span {k} at {t}: {q:?}"
            );
        }
    }
}

/// The conic of the pin's `a_piece_made_a_curve_reads_back_as_itself` (from (0, 0) to (3, 0.5),
/// apex (1, 2), weight 0.4) made a curve reads back as the ellipse arc it is: its ends the
/// curve's, and every point of the curve on the arc's ellipse.
#[test]
fn the_pin_s_conic_made_a_curve_reads_back_as_its_ellipse_arc() {
    let w = 0.4;
    let c = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![[0., 0., 3.], [1., 2., 3.], [3., 0.5, 3.]],
        Some(vec![1., w, 1.]),
    );
    let s = read(&c, whole(&c)).expect("an ellipse arc");
    let Segment::Ellipse {
        centre,
        major,
        ratio,
        start,
        end,
        ..
    } = s
    else {
        panic!("{s:?}")
    };
    assert_eq!((start, end), (p(0., 0.), p(3., 0.5)));
    let m2 = major.x * major.x + major.y * major.y;
    let on = |q: Point2| {
        let d = q - centre;
        let x = (d.x * major.x + d.y * major.y) / m2;
        let y = (d.y * major.x - d.x * major.y) / (ratio * m2);
        x * x + y * y - 1.0
    };
    for t in [0.0, 0.2, 0.5, 0.8, 1.0] {
        let q = c.point(t);
        assert!(on(p(q.x, q.y)).abs() < 1e-12, "{t}");
    }
    // the arc is the curve's side of the ellipse: its middle among the curve's points
    let mid = s.point_at(0.5);
    let near_mid = (0..=100)
        .map(|i| {
            let q = c.point(f64::from(i) / 100.0);
            p(q.x, q.y).distance(mid)
        })
        .fold(f64::INFINITY, f64::min);
    assert!(near_mid < 0.05, "{s:?}");
}

/// The pin's `free_form` keeps any rational quadratic span as its `Seg2::Conic` (middle weight
/// `w1 / sqrt(w0 w2)`); an ellipse span whose weight is within `conic_ellipse`'s margin of 1
/// (its axes not certified) reads as that held conic (`Segment::Conic`, PF1614), its weight
/// normalised to end weights 1, either as one span or span by span, never unread. Each held
/// arc's points are the curve's.
#[test]
fn a_conic_too_near_a_parabola_to_certify_reads_as_the_held_conic() {
    let w = 1.0 - 1e-8;
    let c = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 1.],
        vec![[0., 0., 3.], [1., 2., 3.], [3., 0.5, 3.]],
        Some(vec![2., 2.0 * w, 2.]),
    );
    let s = read(&c, whole(&c)).expect("the held conic");
    let Segment::Conic {
        start,
        apex,
        end,
        weight,
    } = s
    else {
        panic!("{s:?}")
    };
    assert_eq!((start, apex, end), (p(0., 0.), p(1., 2.), p(3., 0.5)));
    assert!((weight - w).abs() <= 4.0 * f64::EPSILON, "{weight}");
    for t in [0.1, 0.3, 0.5, 0.7, 0.9] {
        let q = c.point(t);
        assert!(s.point_at(t).distance(p(q.x, q.y)) < 1e-12, "{t}");
    }
    assert_eq!(read_spans(&c, whole(&c)), Some(vec![s]));

    // two such spans read one by one, meeting at the joint
    let two = nurbs(
        2,
        vec![0., 0., 0., 1., 1., 2., 2., 2.],
        vec![
            [0., 0., 3.],
            [1., 2., 3.],
            [3., 0.5, 3.],
            [5., -1., 3.],
            [6., 1., 3.],
        ],
        Some(vec![1., w, 1., w, 1.]),
    );
    assert_eq!(read(&two, whole(&two)), None, "no one segment");
    let spans = read_spans(&two, whole(&two)).expect("two held conics");
    assert_eq!(spans.len(), 2, "{spans:?}");
    for (k, s) in spans.iter().enumerate() {
        assert!(matches!(s, Segment::Conic { .. }), "span {k}: {s:?}");
        for t in [0.25, 0.5, 0.75] {
            let q = two.point(k as f64 + t);
            assert!(
                s.point_at(t).distance(p(q.x, q.y)) < 1e-12,
                "span {k} at {t}"
            );
        }
    }
    assert_eq!(spans[0].end(), spans[1].start());
}
