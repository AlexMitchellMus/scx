// Written for solidcorex. Apache-2.0.
//! Sketch splines as Bézier pieces (`scx_planar::spline`, research 88 PT26), judged against
//! truths, never pin numbers: a fit spline passes through its points with C2 joints and
//! natural (zero second derivative) ends; a closed fit is C2 across its closing point; a
//! straight run fits straight; a control spline's pieces agree with de Boor evaluation, end
//! on its end controls when open and close C2 when closed; the pin's refusals are typed.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic
)]

use scx_num::vector2d::{Point2, Vec2};
use scx_planar::Seg2;
use scx_planar::spline::{
    Closure, SplineError, control_beziers, control_pieces, control_point, fit_beziers, fit_pieces,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn len(v: Vec2) -> f64 {
    scx_num::fmath::hypot(v.x, v.y)
}

/// First and second derivative of a Bézier at `t` (0 or 1 only needed), by differences.
fn d1(c: &[Point2], t: f64) -> Vec2 {
    let n = (c.len() - 1) as f64;
    if t == 0.0 {
        (c[1] - c[0]) * n
    } else {
        (c[c.len() - 1] - c[c.len() - 2]) * n
    }
}

fn d2(c: &[Point2], t: f64) -> Vec2 {
    let n = (c.len() - 1) as f64;
    let k = c.len();
    let f = n * (n - 1.0);
    if t == 0.0 {
        (c[2] - c[1] - (c[1] - c[0])) * f
    } else {
        (c[k - 1] - c[k - 2] - (c[k - 2] - c[k - 3])) * f
    }
}

fn casteljau(c: &[Point2], t: f64) -> Point2 {
    let mut v = c.to_vec();
    while v.len() > 1 {
        v = v.windows(2).map(|w| w[0] + (w[1] - w[0]) * t).collect();
    }
    v[0]
}

fn chord(a: Point2, b: Point2) -> f64 {
    len(b - a)
}

const PTS: [(f64, f64); 6] = [
    (0.0, 0.0),
    (10.0, 4.0),
    (17.0, -3.0),
    (25.0, 1.0),
    (31.0, 9.0),
    (40.0, 6.0),
];

#[test]
fn an_open_fit_passes_its_points_with_c2_joints_and_natural_ends() {
    let pts: Vec<Point2> = PTS.iter().map(|&(x, y)| p(x, y)).collect();
    let b = fit_beziers(&pts, Closure::Open).unwrap();
    assert_eq!(b.len(), pts.len() - 1);
    for (i, c) in b.iter().enumerate() {
        assert_eq!(c[0], pts[i]);
        assert_eq!(c[3], pts[i + 1]);
    }
    // Pieces are parametrised over [0,1] each; the spline's parameter is chord length, so
    // derivatives scale by the chord: d/ds = d/dt / h.
    for i in 0..b.len() - 1 {
        let (h0, h1) = (chord(pts[i], pts[i + 1]), chord(pts[i + 1], pts[i + 2]));
        let (a, c) = (&b[i], &b[i + 1]);
        let t = d1(a, 1.0) / h0 - d1(c, 0.0) / h1;
        assert!(len(t) < 1e-12 * 40.0, "C1 at {i}: {t:?}");
        let k = d2(a, 1.0) / (h0 * h0) - d2(c, 0.0) / (h1 * h1);
        assert!(len(k) < 1e-10, "C2 at {i}: {k:?}");
    }
    assert!(len(d2(&b[0], 0.0)) < 1e-10);
    assert!(len(d2(&b[b.len() - 1], 1.0)) < 1e-10);
}

#[test]
fn collinear_evenly_spaced_points_fit_a_straight_line() {
    let pts: Vec<Point2> = (0..5).map(|i| p(3.0 * i as f64, 2.0 * i as f64)).collect();
    for c in fit_beziers(&pts, Closure::Open).unwrap() {
        for q in c {
            assert!((q.x * 2.0 - q.y * 3.0).abs() < 1e-12, "{q:?} off the line");
        }
    }
}

#[test]
fn two_points_fit_their_segment() {
    let b = fit_beziers(&[p(0.0, 0.0), p(3.0, 6.0)], Closure::Open).unwrap();
    assert_eq!(
        b,
        vec![[p(0.0, 0.0), p(1.0, 2.0), p(2.0, 4.0), p(3.0, 6.0)]]
    );
}

#[test]
fn a_closed_fit_is_c2_across_its_closing_point() {
    let pts = vec![
        p(0.0, 0.0),
        p(10.0, -2.0),
        p(14.0, 7.0),
        p(5.0, 12.0),
        p(-3.0, 6.0),
        p(0.0, 0.0),
    ];
    let b = fit_beziers(&pts, Closure::Closed).unwrap();
    assert_eq!(b.len(), 5);
    let n = b.len();
    for i in 0..n {
        let j = (i + 1) % n;
        let (h0, h1) = (chord(pts[i], pts[i + 1]), chord(pts[j], pts[j + 1]));
        assert_eq!(b[i][3], b[j][0]);
        let t = d1(&b[i], 1.0) / h0 - d1(&b[j], 0.0) / h1;
        assert!(len(t) < 1e-10, "C1 at {i}: {t:?}");
        let k = d2(&b[i], 1.0) / (h0 * h0) - d2(&b[j], 0.0) / (h1 * h1);
        assert!(len(k) < 1e-9, "C2 at {i}: {k:?}");
    }
}

#[test]
fn a_closed_fit_of_a_regular_polygon_is_symmetric() {
    // A square's closed fit has the square's symmetry: each piece is the previous turned a
    // quarter about the centre.
    let pts = vec![
        p(1.0, 0.0),
        p(0.0, 1.0),
        p(-1.0, 0.0),
        p(0.0, -1.0),
        p(1.0, 0.0),
    ];
    let b = fit_beziers(&pts, Closure::Closed).unwrap();
    for i in 0..4 {
        let j = (i + 1) % 4;
        for k in 0..4 {
            let r = p(-b[i][k].y, b[i][k].x);
            assert!(r.distance(b[j][k]) < 1e-12, "{i} {k}");
        }
    }
}

#[test]
fn fits_refuse_what_the_pin_refuses() {
    assert_eq!(
        fit_beziers(&[p(0.0, 0.0)], Closure::Open),
        Err(SplineError::TooFewPoints { need: 2, got: 1 })
    );
    assert_eq!(
        fit_beziers(&[p(0.0, 0.0), p(f64::NAN, 1.0)], Closure::Open),
        Err(SplineError::NotFinite)
    );
    let open = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)];
    assert_eq!(
        fit_beziers(&open, Closure::Closed),
        Err(SplineError::NotClosed)
    );
    let flat = [
        p(0.0, 0.0),
        p(1.0, 0.0),
        p(0.0, 0.0),
        p(1.0, 0.0),
        p(0.0, 0.0),
    ];
    assert_eq!(
        fit_beziers(&flat, Closure::Closed),
        Err(SplineError::NotClosed)
    );
    let far = [p(0.0, 0.0), p(2e9, 0.0), p(1.0, 1.0), p(0.0, 0.0)];
    assert_eq!(
        fit_beziers(&far, Closure::Closed),
        Err(SplineError::NotFinite)
    );
    let many = vec![p(0.0, 0.0); 16_385];
    assert_eq!(
        fit_beziers(&many, Closure::Open),
        Err(SplineError::TooManyPoints { got: 16_385 })
    );
}

#[test]
fn fit_pieces_are_cubics() {
    let pts: Vec<Point2> = PTS.iter().map(|&(x, y)| p(x, y)).collect();
    let pieces = fit_pieces(&pts, Closure::Open).unwrap();
    assert!(pieces.iter().all(|s| matches!(s, Seg2::Cubic { .. })));
}

const CTRL: [(f64, f64); 7] = [
    (0.0, 0.0),
    (4.0, 9.0),
    (11.0, 10.0),
    (15.0, 2.0),
    (22.0, -4.0),
    (28.0, 3.0),
    (30.0, 12.0),
];

#[test]
fn open_control_pieces_agree_with_de_boor_and_end_on_the_end_controls() {
    let ctrl: Vec<Point2> = CTRL.iter().map(|&(x, y)| p(x, y)).collect();
    for degree in 1..=6 {
        let b = control_beziers(&ctrl, degree, Closure::Open).unwrap();
        assert_eq!(b.len(), ctrl.len() - degree);
        assert_eq!(b[0].start(), ctrl[0]);
        assert_eq!(b[b.len() - 1].end(), ctrl[ctrl.len() - 1]);
        let spans = b.len() as f64;
        for (s, piece) in b.iter().enumerate() {
            assert_eq!(piece.degree(), degree);
            for k in 0..=8 {
                let u = k as f64 / 8.0;
                let t = (s as f64 + u) / spans;
                let want = control_point(&ctrl, degree, t).unwrap();
                let got = casteljau(piece.controls(), u);
                assert!(
                    got.distance(want) < 1e-12 * 30.0,
                    "deg {degree} span {s} u {u}"
                );
            }
        }
        for w in b.windows(2) {
            assert!(w[0].end().distance(w[1].start()) < 1e-12 * 30.0);
        }
    }
}

#[test]
fn a_cubic_control_spline_is_c2_at_its_joints() {
    let ctrl: Vec<Point2> = CTRL.iter().map(|&(x, y)| p(x, y)).collect();
    let b = control_beziers(&ctrl, 3, Closure::Open).unwrap();
    for w in b.windows(2) {
        let (a, c) = (w[0].controls(), w[1].controls());
        assert!(len(d1(a, 1.0) - d1(c, 0.0)) < 1e-11);
        assert!(len(d2(a, 1.0) - d2(c, 0.0)) < 1e-10);
    }
}

#[test]
fn too_few_controls_lower_the_degree() {
    let ctrl = [p(0.0, 0.0), p(1.0, 2.0), p(3.0, 0.0)];
    let b = control_beziers(&ctrl, 5, Closure::Open).unwrap();
    assert_eq!(b.len(), 1);
    assert_eq!(b[0].controls(), &ctrl);
    let lines = control_pieces(&ctrl[..2], 3, Closure::Open).unwrap();
    assert_eq!(
        lines,
        vec![Seg2::Line {
            a: ctrl[0],
            b: ctrl[1]
        }]
    );
}

#[test]
fn a_closed_control_spline_closes_c2() {
    let ctrl = [
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(12.0, 8.0),
        p(4.0, 12.0),
        p(-3.0, 6.0),
    ];
    let b = control_beziers(&ctrl, 3, Closure::Closed).unwrap();
    assert_eq!(b.len(), ctrl.len());
    let n = b.len();
    assert_eq!(b[n - 1].end(), b[0].start());
    for i in 0..n {
        let (a, c) = (b[i].controls(), b[(i + 1) % n].controls());
        assert!(a[3].distance(c[0]) < 1e-12 * 20.0);
        assert!(len(d1(a, 1.0) - d1(c, 0.0)) < 1e-11);
        assert!(len(d2(a, 1.0) - d2(c, 0.0)) < 1e-10);
    }
    // A uniform cubic B-spline's span starts at (p0 + 4 p1 + p2) / 6.
    let want = p(
        (ctrl[0].x + 4.0 * ctrl[1].x + ctrl[2].x) / 6.0,
        (ctrl[0].y + 4.0 * ctrl[1].y + ctrl[2].y) / 6.0,
    );
    assert!(b[0].start().distance(want) < 1e-12 * 20.0);
}

#[test]
fn control_splines_refuse_what_the_pin_refuses() {
    let ctrl = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0)];
    assert_eq!(
        control_beziers(&ctrl, 3, Closure::Closed),
        Err(SplineError::TooFewPoints { need: 4, got: 3 })
    );
    assert_eq!(
        control_beziers(&ctrl, 0, Closure::Open),
        Err(SplineError::Degree { degree: 0 })
    );
    assert_eq!(
        control_beziers(&ctrl, 10, Closure::Open),
        Err(SplineError::Degree { degree: 10 })
    );
    assert_eq!(
        control_beziers(&[p(0.0, f64::INFINITY), p(1.0, 0.0)], 1, Closure::Open),
        Err(SplineError::NotFinite)
    );
}
