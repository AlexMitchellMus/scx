// Written for solidcorex. Apache-2.0.
//! A hyperbola and a Bezier of degree 4 to 9 as revolve profile segments (PF1274): each turns
//! to the exact procedural revolution of the curve, as a cubic does (row PT1004).
//!
//! Truths: the body passes the kernel's check and encloses Pappus's volume
//! `pi |∮ rho^2 dh|` times the turned fraction, the integral taken here by Gauss quadrature
//! over the rational Bezier evaluated on its own (homogeneous de Casteljau), not the
//! kernel's curve; a full turn has one face per segment. An inner control point on the axis
//! is refused.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::{MakeError, Turn, Unsupported, revolve};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

type Q = [f64; 2];

fn frames() -> [Frame; 2] {
    [
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Frame::new(
            Point3::new(1250.0, -2125.0, 600.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(-3.0, 0.5, 1.0),
        )
        .unwrap(),
    ]
}

fn p(a: Q) -> Point2 {
    Point2::from(a)
}

fn region(loop_: Vec<Segment>) -> Region {
    Region::new(loop_, vec![], Document::default().resolution()).unwrap()
}

/// The point at `t` of the rational Bezier of `pts` and `w`, by de Casteljau on the
/// homogeneous points.
fn eval(pts: &[Q], w: &[f64], t: f64) -> Q {
    let mut h: Vec<[f64; 3]> = pts
        .iter()
        .zip(w)
        .map(|(q, &k)| [q[0] * k, q[1] * k, k])
        .collect();
    while h.len() > 1 {
        h = h
            .windows(2)
            .map(|a| core::array::from_fn(|i| (1.0 - t) * a[0][i] + t * a[1][i]))
            .collect();
    }
    [h[0][0] / h[0][2], h[0][1] / h[0][2]]
}

/// `∫ rho^2 dh` along the rational Bezier, by a 5-point Gauss rule on 400 panels with the
/// derivative by central differences of step 1e-6 (both far below the 1e-8 asked).
fn rho2_dh(pts: &[Q], w: &[f64]) -> f64 {
    let x = [
        0.0,
        -0.538_469_310_105_683,
        0.538_469_310_105_683,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    let g = [
        0.568_888_888_888_889,
        0.478_628_670_499_366,
        0.478_628_670_499_366,
        0.236_926_885_056_189,
        0.236_926_885_056_189,
    ];
    let panels: i32 = 400;
    let mut sum = 0.0;
    for k in 0..panels {
        let k = f64::from(k);
        let (a, b) = (k / f64::from(panels), (k + 1.0) / f64::from(panels));
        for (xi, gi) in x.iter().zip(g) {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * xi;
            let e = 1e-6;
            let dh = (eval(pts, w, t + e)[1] - eval(pts, w, t - e)[1]) / (2.0 * e);
            let r = eval(pts, w, t)[0];
            sum += 0.5 * (b - a) * gi * r * r * dh;
        }
    }
    sum
}

/// The curve of `pts`, `w` from `(4, 0)` up to `(4, 6)`, closed by the line back down at
/// `rho = 4`; Pappus's whole-turn volume `pi |∮ rho^2 dh|`.
fn closed(curve: Segment, pts: &[Q], w: &[f64]) -> (Region, f64) {
    let r = region(vec![curve, Segment::line(p([4.0, 6.0]), p([4.0, 0.0]))]);
    let v = PI * (rho2_dh(pts, w) - 16.0 * 6.0).abs();
    (r, v)
}

fn turned(region: &Region, want: f64) {
    for frame in frames() {
        for (turn, f, faces) in [
            (Turn::Full, 1.0, 2),
            (
                Turn::Partial {
                    from: 0.25,
                    to: 0.25 + FRAC_PI_2,
                },
                0.25,
                4,
            ),
        ] {
            let m = revolve(
                region,
                &frame,
                turn,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{bad:?}");
            assert_eq!(m.body.faces().len(), faces);
            let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(frame.origin());
            let got = mass(
                &m.body,
                &spec,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .volume;
            let w = want * f;
            assert!((got - w).abs() <= 1e-8 * w, "{got} vs {w}");
        }
    }
}

#[test]
fn a_hyperbola_revolves_to_its_exact_revolution_of_pappus_volume() {
    let pts = [[4.0, 0.0], [8.0, 3.0], [4.0, 6.0]];
    let w = [1.0, 2.0, 1.0];
    let curve = Segment::hyperbola(p(pts[0]), p(pts[1]), p(pts[2]), w[1]).unwrap();
    let (r, v) = closed(curve, &pts, &w);
    turned(&r, v);
}

#[test]
fn a_bezier_of_degree_five_revolves_to_its_exact_revolution_of_pappus_volume() {
    let pts = [
        [4.0, 0.0],
        [7.0, 1.0],
        [9.0, 2.0],
        [9.0, 4.0],
        [7.0, 5.0],
        [4.0, 6.0],
    ];
    let w = [1.0; 6];
    let curve = Segment::bezier(&pts.map(p)).unwrap();
    let (r, v) = closed(curve, &pts, &w);
    turned(&r, v);
}

#[test]
fn a_bezier_with_an_inner_control_point_on_the_axis_is_refused() {
    let pts = [[1.0, 0.0], [0.0, 1.5], [1.0, 3.0], [2.0, 4.5], [3.0, 6.0]];
    let curve = Segment::bezier(&pts.map(p)).unwrap();
    let r = region(vec![
        curve,
        Segment::line(p([3.0, 6.0]), p([5.0, 6.0])),
        Segment::line(p([5.0, 6.0]), p([5.0, 0.0])),
        Segment::line(p([5.0, 0.0]), p([1.0, 0.0])),
    ]);
    let e = revolve(
        &r,
        &frames()[0],
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_err();
    assert!(
        matches!(e, MakeError::Unsupported(Unsupported::Segment(_))),
        "{e:?}"
    );
}
