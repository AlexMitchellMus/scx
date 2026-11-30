// Written for solidcorex. Apache-2.0.
//! Truth tests for an edge's length (TP-sctests-a, research 81 §47; 83 §5): the pin's
//! `curve_length_holds_its_accuracy`, `curve_length_bound` and the length part of
//! `edge_properties_hold_their_accuracy`, against closed forms and independent quadrature.
//! Every curve is a one-edge wire; its length is asked at each accuracy from 1e-3 down, and
//! the miss must be within the accuracy asked (to the rounding of the curve's own size) and
//! within the error the answer states. No number is read from the pin or from an earlier run
//! of scx.
//!
//! References: circular arcs `r * angle`; the parabola `(a t, a^2 t^2)`, whose speed
//! `a sqrt(1 + 4 a^2 t^2)` integrates in closed form to `a sqrt(1 + 4 a^2) / 2 +
//! asinh(2 a) / 4`; a quadratic Bezier's speed `sqrt(a t^2 + b t + c)` by its antiderivative;
//! an ellipse's perimeter by the periodic trapezoid rule (geometric convergence); a quintic's
//! length by composite 5-point Gauss-Legendre of its hodograph.
//!
//! Not ported, each by intent: the pin's bracket queries (`length_bound`'s floor, piece cap
//! and "at most" limit) have no counterpart, since `edge_length` returns a value with its
//! stated error and no bracket; the tube terms of `edge_properties` (area, volume and
//! moments of a tube about the curve) are not built (`scx-mass/src/edge.rs` header).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{Document, FinishCause, GeometryCause};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_mass::{Estimate, RelAccuracy, edge_length};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::made::{Defect, MakeError, wire};

fn nurbs(degree: usize, knots: &[f64], pts: &[[f64; 3]], w: Option<Vec<f64>>) -> Curve {
    Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(degree, knots.to_vec()).unwrap(),
            pts.to_vec(),
            w,
        )
        .unwrap(),
    ))
}

fn domain(c: &Curve) -> (f64, f64) {
    match c {
        Curve::Nurbs(n) => (n.domain().min(), n.domain().max()),
        _ => panic!("no natural domain"),
    }
}

/// The length of `curve` over `[lo, hi]` at accuracy `acc`.
fn length(curve: &Curve, lo: f64, hi: f64, acc: f64) -> Result<Estimate, scx_mass::MassError> {
    let body = wire(curve, Extent1d::new(lo, hi).unwrap(), &Document::default()).unwrap();
    let edge = body.edges().next().unwrap();
    edge_length(
        edge,
        RelAccuracy::new(acc).unwrap(),
        &mut Scratch::new(),
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
}

/// The miss of `curve`'s length over `[lo, hi]` from `exact` is within the accuracy asked, at
/// every accuracy `1e-3 ..= 10^-tightest`, plus `64` ulps of `reach + exact` (the curve's
/// own rounding), and within the error the answer states plus the same.
fn holds(what: &str, curve: &Curve, lo: f64, hi: f64, exact: f64, reach: f64, tightest: i32) {
    for e in 3..=tightest {
        let acc = 10f64.powi(-e);
        let est = length(curve, lo, hi, acc).unwrap_or_else(|err| panic!("{what} 1e-{e}: {err}"));
        let floor = 64.0 * f64::EPSILON * (reach + exact);
        let miss = (est.value - exact).abs();
        assert!(
            miss <= acc * exact + floor,
            "{what} 1e-{e}: {} against {exact}, miss {miss:e}",
            est.value
        );
        assert!(
            miss <= est.error + floor,
            "{what} 1e-{e}: miss {miss:e} not covered by the stated error {:e}",
            est.error
        );
    }
}

fn holds_whole(what: &str, curve: &Curve, exact: f64, reach: f64, tightest: i32) {
    let (lo, hi) = domain(curve);
    holds(what, curve, lo, hi, exact, reach, tightest);
}

/// A rational quadratic circle of `radius` about `centre` in the plane `z = centre.z`, through
/// the arcs `degs` (each under 180) in turn, one arc a span of width `step` from knot `first`,
/// joined at double knots: G2, but where two arcs differ the speed jumps (C0 in the
/// parameter). The middle point of an arc of angle `2 h` is at `radius / cos h`, weighted `cos h`.
fn arcs(radius: f64, centre: [f64; 3], degs: &[f64], first: f64, step: f64) -> Curve {
    let at = |r: f64, a: f64| [centre[0] + r * a.cos(), centre[1] + r * a.sin(), centre[2]];
    let mut pts = vec![at(radius, 0.0)];
    let mut weights = vec![1.0];
    let mut knots = vec![first; 3];
    let mut start = 0.0_f64;
    for (i, d) in degs.iter().enumerate() {
        let half = d.to_radians() / 2.0;
        pts.push(at(radius / half.cos(), start + half));
        weights.push(half.cos());
        pts.push(at(radius, start + 2.0 * half));
        weights.push(1.0);
        let k = first + (i + 1) as f64 * step;
        knots.extend([k, k]);
        start += 2.0 * half;
    }
    knots.push(first + degs.len() as f64 * step);
    nurbs(2, &knots, &pts, Some(weights))
}

const SIX: [f64; 6] = [30.0, 50.0, 70.0, 40.0, 80.0, 90.0];

/// An arc is its radius times its angle, at the origin and a hundred thousand away, for each
/// accuracy (the pin's `a_circular_arc_is_its_radius_times_its_angle`).
#[test]
fn a_rational_arc_is_its_radius_times_its_angle() {
    let r = 7.5;
    for (centre, degs) in [
        ([0.0; 3], vec![90.0]),
        ([0.0; 3], vec![90.0, 90.0, 90.0]),
        ([1e5; 3], vec![120.0]),
        ([0.0; 3], vec![120.0]),
    ] {
        let c = arcs(r, centre, &degs, 0.0, 1.0);
        let exact = r * degs.iter().sum::<f64>().to_radians();
        holds_whole(
            &format!("arc {degs:?} at {:e}", centre[0]),
            &c,
            exact,
            centre[0].abs() + r,
            10,
        );
    }
}

/// A circle of six unequal arcs, its speed jumping at each of five double knots, on knots
/// that straddle zero and are not dyadic (the pin's offset-knot and unequal-arc cases).
#[test]
fn a_circle_of_unequal_arcs_is_its_circumference_on_any_knots() {
    let r = 5.0;
    for (first, step) in [
        (0.0, 1.0),
        (-0.01 * 9.0 - 0.003, 0.017 * 19.0 + 0.001),
        (-0.1, 0.4),
        (-2.7, 3.3),
        (-0.37, 0.13),
    ] {
        let c = arcs(r, [0.0; 3], &SIX, first, step);
        holds_whole(&format!("circle {first} {step}"), &c, TAU * r, r, 10);
    }
}

/// A piece of a circle of six unequal arcs is its radius times its angle: every interval from
/// a knot to a later knot, and from a knot to the middle of a span (each span's middle
/// parameter is the middle of its arc, the arc being symmetric in its weights).
#[test]
fn a_piece_of_a_circle_is_its_radius_times_its_angle() {
    let r = 5.0;
    let (first, step) = (-0.37, 0.13);
    let c = arcs(r, [0.0; 3], &SIX, first, step);
    let knot = |i: usize| first + i as f64 * step;
    let angle_to = |i: usize| SIX.iter().take(i).sum::<f64>();
    for i in 0..SIX.len() {
        for j in i + 1..=SIX.len() {
            let exact = r * (angle_to(j) - angle_to(i)).to_radians();
            holds(
                &format!("knots {i} to {j}"),
                &c,
                knot(i),
                knot(j),
                exact,
                r,
                10,
            );
            let middle = 0.5 * (knot(j - 1) + knot(j));
            let exact = r * (angle_to(j - 1) + SIX[j - 1] / 2.0 - angle_to(i)).to_radians();
            holds(
                &format!("knot {i} to the middle of span {j}"),
                &c,
                knot(i),
                middle,
                exact,
                r,
                10,
            );
        }
    }
}

/// The antiderivative of `sqrt(a t^2 + b t + c)`, `a > 0`, over `[0, 1]`.
fn quadratic_root_integral(a: f64, b: f64, c: f64) -> f64 {
    let f = |t: f64| {
        let s = (a * t * t + b * t + c).sqrt();
        let u = 2.0 * a * t + b;
        let disc = 4.0 * a * c - b * b;
        u * s / (4.0 * a) + disc / (8.0 * a.powf(1.5)) * (2.0 * a.sqrt() * s + u).ln()
    };
    f(1.0) - f(0.0)
}

/// A collinear cubic along x at 0, 1, 7, 10 has length 10 whatever its speed.
#[test]
fn a_collinear_cubic_is_its_chord_whatever_its_speed() {
    let c = nurbs(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [7.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
        ],
        None,
    );
    holds_whole("collinear cubic", &c, 10.0, 10.0, 10);
}

/// A quadratic Bezier, its degree-elevated cubic and a half of that cubic have the length of
/// the closed form `int sqrt(a t^2 + b t + c)`.
#[test]
fn a_parabola_and_its_degree_elevated_cubic_have_the_closed_form_length() {
    let (p0, p1, p2) = ([0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 0.0, 0.0]);
    // B' = 2 (P1 - P0) + 2 t (P2 - 2 P1 + P0)
    let d0 = [2.0 * (p1[0] - p0[0]), 2.0 * (p1[1] - p0[1])];
    let dd = [
        2.0 * (p2[0] - 2.0 * p1[0] + p0[0]),
        2.0 * (p2[1] - 2.0 * p1[1] + p0[1]),
    ];
    let a = dd[0] * dd[0] + dd[1] * dd[1];
    let b = 2.0 * (d0[0] * dd[0] + d0[1] * dd[1]);
    let c = d0[0] * d0[0] + d0[1] * d0[1];
    let exact = quadratic_root_integral(a, b, c);
    let quad = nurbs(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &[p0, p1, p2], None);
    holds_whole("quadratic", &quad, exact, 3.0, 10);
    let third = |x: [f64; 3], y: [f64; 3]| {
        [
            (x[0] + 2.0 * y[0]) / 3.0,
            (x[1] + 2.0 * y[1]) / 3.0,
            (x[2] + 2.0 * y[2]) / 3.0,
        ]
    };
    let cubic = nurbs(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[p0, third(p0, p1), third(p2, p1), p2],
        None,
    );
    holds_whole("elevated cubic", &cubic, exact, 3.0, 10);
    // the first half of the same speed: t = s / 2
    let half = 0.5 * quadratic_root_integral(a * 0.25, b * 0.5, c);
    holds("first half", &cubic, 0.0, 0.5, half, 3.0, 10);
}

/// The length of the parabola `y = x^2` over `[0, a]`.
fn parabola_length(a: f64) -> f64 {
    a * (1.0 + 4.0 * a * a).sqrt() / 2.0 + (2.0 * a).asinh() / 4.0
}

/// The parabola `(a t, a^2 t^2)` as a quadratic, and as rational reparametrisations with
/// weights `1, w, w^2` (the same curve, so the same length, whatever `w`).
#[test]
fn a_parabola_holds_every_accuracy_polynomial_or_rational() {
    for a in [1.0_f64, 4.0, 10.0, 16.0] {
        let pts = [[0.0, 0.0, 0.0], [a / 2.0, 0.0, 0.0], [a, a * a, 0.0]];
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let exact = parabola_length(a);
        holds_whole(
            &format!("a {a}"),
            &nurbs(2, &knots, &pts, None),
            exact,
            a * a,
            10,
        );
        for w in [1.0, 2.0, 4.0, 0.5, 0.25] {
            let c = nurbs(2, &knots, &pts, Some(vec![1.0, w, w * w]));
            holds_whole(&format!("a {a} w {w}"), &c, exact, a * a, 10);
        }
    }
}

/// The control points of a degree-5 curve, small integers: scaled by a power of two and moved
/// by `1e6` they stay exact, so the moved curve is the same shape.
const QUINTIC: [[f64; 3]; 6] = [
    [0.0, 0.0, 0.0],
    [3.0, 1.0, 0.0],
    [5.0, 4.0, 1.0],
    [6.0, 2.0, 3.0],
    [9.0, 5.0, 2.0],
    [10.0, 7.0, 4.0],
];

/// The length of [`QUINTIC`] (one span on `[0, 1]`) by composite 5-point Gauss-Legendre over
/// 400 pieces of its hodograph `5 sum_i B_(i,4) (P_(i+1) - P_i)`: exact to rounding (the
/// rule's error is `O(h^10)`).
fn quintic_length() -> f64 {
    let s = (10.0_f64 / 7.0).sqrt();
    let inner = (5.0 - 2.0 * s).sqrt() / 3.0;
    let outer = (5.0 + 2.0 * s).sqrt() / 3.0;
    let w_inner = (322.0 + 13.0 * 70f64.sqrt()) / 900.0;
    let w_outer = (322.0 - 13.0 * 70f64.sqrt()) / 900.0;
    let rule = [
        (0.0, 128.0 / 225.0),
        (-inner, w_inner),
        (inner, w_inner),
        (-outer, w_outer),
        (outer, w_outer),
    ];
    let speed = |t: f64| {
        let b = [
            (1.0 - t).powi(4),
            4.0 * t * (1.0 - t).powi(3),
            6.0 * t * t * (1.0 - t).powi(2),
            4.0 * t.powi(3) * (1.0 - t),
            t.powi(4),
        ];
        let mut d = [0.0; 3];
        for (i, bi) in b.iter().enumerate() {
            for (c, dc) in d.iter_mut().enumerate() {
                *dc += 5.0 * bi * (QUINTIC[i + 1][c] - QUINTIC[i][c]);
            }
        }
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
    };
    let pieces = 400;
    let h = 1.0 / f64::from(pieces);
    (0..pieces)
        .map(|j| {
            let mid = (f64::from(j) + 0.5) * h;
            rule.iter()
                .map(|(x, w)| w * speed(mid + 0.5 * h * x))
                .sum::<f64>()
                * 0.5
                * h
        })
        .sum()
}

/// A degree-5 curve of size `2^-10` and `2^-7` placed `1e6` from the origin holds every
/// accuracy: its rounding and the bound on it scale with the curve's size, not its position.
#[test]
fn a_small_curve_far_from_the_origin_holds_every_accuracy() {
    let exact = quintic_length();
    let knots = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0];
    for scale in [2f64.powi(-10), 2f64.powi(-7)] {
        for offset in [0.0, 1e6] {
            let pts: Vec<[f64; 3]> = QUINTIC
                .iter()
                .map(|p| p.map(|c| offset + scale * c))
                .collect();
            let curve = nurbs(5, &knots, &pts, None);
            // the rounding of the points is that of their distance from the origin
            holds_whole(
                &format!("quintic {scale:e} at {offset:e}"),
                &curve,
                scale * exact,
                offset,
                9,
            );
        }
    }
}

/// A cubic of two knot spans, `[0, 0.4]` and `[0.4, 1]`, through `points`.
fn two_span_cubic(points: &[[f64; 3]; 5], w: Option<Vec<f64>>) -> Curve {
    nurbs(3, &[0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0], points, w)
}

/// A curve whose control points are all one point, or differ by a few ulps, is a point to
/// rounding: the pin measures its length as 0 (or within its control polygon, by the convex
/// hull property); here no edge of it is made, for a body refuses an edge shorter than its
/// accuracy, naming the length (`EdgeTooShort`). Weighted or not, at every scale.
#[test]
fn a_curve_that_is_a_point_to_rounding_is_no_edge() {
    for m in [1e-3, 1.0, 1e6] {
        let base: [f64; 3] = [0.3 * m, -0.7 * m, 0.11 * m];
        let mut near = [base; 5];
        for (i, q) in near.iter_mut().enumerate() {
            for _ in 0..i {
                q[0] = q[0].next_up();
                q[2] = q[2].next_down();
            }
        }
        for points in [[base; 5], near] {
            for w in [None, Some(vec![1.0, 0.5, 2.0, 0.25, 1.0])] {
                let c = two_span_cubic(&points, w.clone());
                match wire(&c, Extent1d::new(0.0, 1.0).unwrap(), &Document::default()) {
                    Err(MakeError::Defect(Defect::Finish(FinishCause::Geometry(
                        GeometryCause::EdgeTooShort {
                            length, allowed, ..
                        },
                    )))) => {
                        // the length is at most the control polygon's, a few ulps of the position
                        assert!(
                            length.mm() <= 64.0 * f64::EPSILON * m.max(1.0),
                            "{length:?}"
                        );
                        assert!(allowed.mm() > length.mm());
                    }
                    other => panic!("|P| ~ {m:e}, weights {w:?}: {other:?}"),
                }
            }
        }
    }
}

fn frame_at(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// A circle kind's arc is its radius times its angle across the angle 0, small and large,
/// in a tilted plane away from the origin; and a quarter circle with the origin of
/// computation 1e6 away still holds its length (the length part of the pin's far-origin
/// edge-properties test).
#[test]
fn a_circle_arc_is_its_radius_times_its_angle() {
    for centre in [[3.0, -7.0, 11.0], [1e6, -1e6, 1e6]] {
        let f = frame_at(centre, [2.0, 1.0, -2.0], [1.0, 2.0, 2.0]);
        for radius in [5.0, 1e-3, 1e4] {
            let circle =
                Curve::Circle(Circle::new(f, Length::from_mm(radius), Sense::Forward).unwrap());
            for (lo, hi) in [
                (0.0, 360.0),
                (30.0, 250.0),
                (-90.0, 45.0),
                (0.0, 1.0),
                (10.0, 359.0),
                (0.0, 90.0),
            ] {
                let (a, b): (f64, f64) = (lo, hi);
                let (a, b) = (a.to_radians(), b.to_radians());
                holds(
                    &format!("r {radius} [{lo}, {hi}] at {:e}", centre[0]),
                    &circle,
                    a,
                    b,
                    radius * (b - a),
                    centre[0].abs() + radius,
                    10,
                );
            }
        }
    }
}

/// A segment is its end-to-end distance (the line kind runs from its origin at `t = 0` to
/// origin plus direction at `t = 1`).
#[test]
fn a_segment_is_its_end_to_end_distance() {
    let (a, b) = (Point3::new(-1.0, 2.0, 0.5), Point3::new(4.0, -3.0, 2.5));
    let line = Curve::Line(Line::new(a, b - a).unwrap());
    holds("segment", &line, 0.0, 1.0, (b - a).length(), 5.0, 10);
    holds(
        "half segment",
        &line,
        0.25,
        0.75,
        0.5 * (b - a).length(),
        5.0,
        10,
    );
}

/// An ellipse that is not a circle integrates and holds every accuracy: its perimeter by the
/// periodic trapezoid rule on `sqrt(a^2 sin^2 + b^2 cos^2)`, which converges geometrically
/// (2000 points: exact to rounding), and a quarter of it by the same rule on the quarter.
#[test]
fn an_ellipse_holds_every_accuracy() {
    let (a, b) = (5.0_f64, 3.0_f64);
    let f = frame_at([3.0, -7.0, 11.0], [2.0, 1.0, -2.0], [1.0, 2.0, 2.0]);
    let ellipse = Curve::Ellipse(
        Ellipse::new(f, Length::from_mm(a), Length::from_mm(b), Sense::Forward).unwrap(),
    );
    let n = 2000;
    let h = TAU / f64::from(n);
    let speed = |s: f64| (a * a * s.sin().powi(2) + b * b * s.cos().powi(2)).sqrt();
    let perimeter: f64 = (0..n).map(|i| speed(f64::from(i) * h)).sum::<f64>() * h;
    holds("ellipse", &ellipse, 0.0, TAU, perimeter, 12.0, 10);
    // a quarter turn, by 5-point Gauss on 200 pieces (a smooth integrand)
    let quarter = {
        let pieces = 200;
        let hh = FRAC_PI_2 / f64::from(pieces);
        let g = [
            (0.0, 128.0 / 225.0),
            (-0.538_469_310_105_683, 0.478_628_670_499_366_5),
            (0.538_469_310_105_683, 0.478_628_670_499_366_5),
            (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
            (0.906_179_845_938_664, 0.236_926_885_056_189_08),
        ];
        (0..pieces)
            .map(|j| {
                let mid = (f64::from(j) + 0.5) * hh;
                g.iter()
                    .map(|(x, w)| w * speed(mid + 0.5 * hh * x))
                    .sum::<f64>()
                    * 0.5
                    * hh
            })
            .sum::<f64>()
    };
    assert!(((perimeter - 4.0 * quarter) / perimeter).abs() < 1e-12);
    holds(
        "ellipse quarter",
        &ellipse,
        0.0,
        FRAC_PI_2,
        quarter,
        12.0,
        10,
    );
}
