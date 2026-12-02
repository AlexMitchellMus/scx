// Written for solidcorex. Apache-2.0.
//! `KnotVector::span_midpoints` (the pin's #22629): the knots that halve every span of a
//! B-spline, held to their closed forms, and a curve with them inserted is the same curve.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use scx_nurbs::{Approach, KnotVector, NurbsCurve};

#[test]
fn the_middle_of_each_span_of_the_domain_comes_back_in_order() {
    // A cubic on [0, 0, 0, 0, 1, 3, 3, 3, 3]: spans [0, 1] and [1, 3], middles 0.5 and 2.
    let cubic = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 3.0, 3.0, 3.0, 3.0]).unwrap();
    assert_eq!(cubic.span_midpoints(), vec![0.5, 2.0]);
    // A repeated inner knot has no span of its own.
    let twice = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    assert_eq!(twice.span_midpoints(), vec![0.5, 1.5]);
    // Knots near the largest finite number, whose sum overflows: the middle is still the
    // average of the two (1.1e308), and the middle of two knots about 0 is 0.
    let huge = KnotVector::new(1, vec![1e308, 1e308, 1.2e308, 1.2e308]).unwrap();
    let [m] = huge.span_midpoints()[..] else {
        panic!("one span")
    };
    assert!((m / 1.1e308 - 1.0).abs() < 1e-15, "{m}");
}

#[test]
fn a_curve_with_every_middle_inserted_is_the_same_curve_with_twice_the_spans() {
    let points: Vec<[f64; 3]> = (0..6)
        .map(|i| {
            let x = f64::from(i);
            [x, (0.9 * x).sin(), 0.2 * x * x]
        })
        .collect();
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0]).unwrap();
    let c = NurbsCurve::new(knots, points, None).unwrap();
    let vector = |c: &NurbsCurve<3>| KnotVector::new(c.degree(), c.knots().to_vec()).unwrap();
    let mids = vector(&c).span_midpoints();
    assert_eq!(mids, vec![0.5, 1.5, 2.5]);
    let mut halved = c.clone();
    for t in &mids {
        halved = halved.insert_knot(*t, 1).unwrap();
    }
    assert_eq!(vector(&halved).span_count(), 2 * vector(&c).span_count());
    for i in 0..=60 {
        let u = 3.0 * f64::from(i) / 60.0;
        let (a, b) = (
            c.point(u, Approach::Below).unwrap(),
            halved.point(u, Approach::Below).unwrap(),
        );
        assert!(a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-12), "{u}");
    }
}
