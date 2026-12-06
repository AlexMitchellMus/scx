// Written for solidcorex. Apache-2.0.
//! Crossings with rational Bézier curves (PF1378 step 2) against closed forms: a cubic
//! through a line at its ends and middle, a line tangent at the cubic's peak, a parabola
//! (as a cubic) through the unit circle, two parabolas through each other, a cubic over its
//! own half, two parabolas touching at their vertex, and the degree limits.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::hypot;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{CrossError, Crossings, Curve2, Pending, Which, crossings};

const RES: f64 = 1e-6;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(RES)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: Point2, b: Point2) -> Curve2 {
    Curve2::Line { start: a, end: b }
}

fn bezier(points: &[Point2]) -> Curve2 {
    Curve2::Bezier {
        points: points.to_vec(),
        weights: vec![1.0; points.len()],
    }
}

fn cross(a: &Curve2, b: &Curve2) -> Crossings {
    crossings(a, b, res(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn dist(a: Point2, b: Point2) -> f64 {
    hypot(a.x - b.x, a.y - b.y)
}

/// `x = 3 t`, `y = 6 t (1 - t) (1 - 2 t)`: on the x axis at `t` 0, 1/2 and 1.
fn wave() -> Curve2 {
    bezier(&[p(0.0, 0.0), p(1.0, 2.0), p(2.0, -2.0), p(3.0, 0.0)])
}

/// `y = x^2` over `[0, 1]`, the parabola's quadratic raised to a cubic.
fn cup() -> Curve2 {
    bezier(&[
        p(0.0, 0.0),
        p(1.0 / 3.0, 0.0),
        p(2.0 / 3.0, 1.0 / 3.0),
        p(1.0, 1.0),
    ])
}

/// `y = 1 - x^2` over `[0, 1]`, raised to a cubic.
fn cap() -> Curve2 {
    bezier(&[
        p(0.0, 1.0),
        p(1.0 / 3.0, 1.0),
        p(2.0 / 3.0, 2.0 / 3.0),
        p(1.0, 0.0),
    ])
}

#[test]
fn a_cubic_crosses_a_line_at_its_ends_and_middle_exactly() {
    let axis = line(p(-1.0, 0.0), p(4.0, 0.0));
    for (a, b, swapped) in [(&wave(), &axis, false), (&axis, &wave(), true)] {
        let c = cross(a, b);
        assert!(c.overlaps.is_empty(), "{c:?}");
        let mut ts: Vec<[f64; 2]> = c
            .meets
            .iter()
            .map(|m| if swapped { m.b } else { m.a })
            .collect();
        ts.sort_by(|x, y| x[0].total_cmp(&y[0]));
        assert_eq!(ts.len(), 3, "{c:?}");
        assert_eq!(ts[0], [0.0, 0.0]);
        assert!(
            ts[1][0] <= 0.5 && 0.5 <= ts[1][1] && ts[1][1] - ts[1][0] <= RES,
            "{ts:?}"
        );
        assert_eq!(ts[2], [1.0, 1.0]);
        for m in &c.meets {
            assert_eq!((m.multiplicity, m.exact), (1, true), "{m:?}");
            assert!(m.at.y.abs() <= 2.0 * RES, "{m:?}");
        }
    }
}

#[test]
fn a_line_on_the_cubics_peak_is_one_touch() {
    // The peak: t = (3 - sqrt 3) / 6, y = sqrt 3 / 3.
    let (t, y) = ((3.0 - 3.0_f64.sqrt()) / 6.0, 3.0_f64.sqrt() / 3.0);
    let c = cross(&wave(), &line(p(0.0, y), p(3.0, y)));
    assert_eq!(c.meets.len(), 1, "{c:?}");
    let m = c.meets[0];
    assert_eq!(m.multiplicity, 2, "{m:?}");
    assert!(dist(m.at, p(3.0 * t, y)) <= 1e-3, "{m:?}");
    assert!(!m.crosses());
}

#[test]
fn a_parabola_as_a_cubic_crosses_the_unit_circle_once() {
    // x^2 + x^4 = 1: x^2 = (sqrt 5 - 1) / 2.
    let x = (0.5 * (5.0_f64.sqrt() - 1.0)).sqrt();
    let arc = Curve2::Conic {
        start: p(1.0, 0.0),
        apex: p(1.0, 1.0),
        end: p(0.0, 1.0),
        weight: FRAC_1_SQRT_2,
    };
    for (a, b) in [(&cup(), &arc), (&arc, &cup())] {
        let c = cross(a, b);
        assert_eq!(c.meets.len(), 1, "{c:?}");
        let m = c.meets[0];
        assert_eq!((m.multiplicity, m.exact), (1, true), "{m:?}");
        assert!(dist(m.at, p(x, x * x)) <= 2.0 * RES, "{m:?}");
    }
}

#[test]
fn a_rational_bezier_quarter_circle_crosses_its_diagonal_at_radius_one() {
    let arc = Curve2::Bezier {
        points: vec![p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)],
        weights: vec![1.0, FRAC_1_SQRT_2, 1.0],
    };
    let c = cross(&line(p(0.0, 0.0), p(2.0, 2.0)), &arc);
    assert_eq!(c.meets.len(), 1, "{c:?}");
    let m = c.meets[0];
    assert_eq!((m.multiplicity, m.exact), (1, true), "{m:?}");
    assert!(
        dist(m.at, p(FRAC_1_SQRT_2, FRAC_1_SQRT_2)) <= 2.0 * RES,
        "{m:?}"
    );
    // By symmetry the middle of the parameter.
    assert!(m.b[0] <= 0.5 && 0.5 <= m.b[1], "{m:?}");
}

#[test]
fn two_beziers_or_a_bezier_and_a_flat_conic_wait() {
    let flat = Curve2::Conic {
        start: p(0.0, 0.0),
        apex: p(1.0, 1.0),
        end: p(2.0, 2.0),
        weight: 0.7,
    };
    for (a, b) in [(cup(), cap()), (cup(), flat.clone()), (flat, cup())] {
        let e = crossings(&a, &b, res(), &mut Budget::unlimited(), &Stop::new()).unwrap_err();
        assert_eq!(e, CrossError::Pending(Pending::BezierPair));
        assert_eq!(e.kind(), ErrorKind::Unsupported);
    }
}

#[test]
fn bezier_degrees_past_the_limit_wait_and_a_point_is_refused() {
    let many: Vec<Point2> = (0..=10).map(|i| p(f64::from(i), 0.0)).collect();
    let go = |a: &Curve2| {
        crossings(
            a,
            &line(p(0.0, -1.0), p(0.0, 1.0)),
            res(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_err()
    };
    let e = go(&bezier(&many));
    assert_eq!(e, CrossError::Pending(Pending::Bezier { degree: 10 }));
    assert_eq!((e.kind(), e.name()), (ErrorKind::Unsupported, "pending"));
    assert_eq!(
        go(&bezier(&[p(0.0, 0.0)])),
        CrossError::Degenerate { curve: Which::A }
    );
    // Degree 9 is the limit, and crosses.
    let nine: Vec<Point2> = (0..=9).map(|i| p(f64::from(i), f64::from(i % 2))).collect();
    let c = cross(&bezier(&nine), &line(p(4.5, -1.0), p(4.5, 2.0)));
    assert_eq!(c.meets.len(), 1, "{c:?}");
}
