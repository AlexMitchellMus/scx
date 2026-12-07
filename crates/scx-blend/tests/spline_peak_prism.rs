// Written for solidcorex. Apache-2.0.
//! A prism 10 high on a profile of two lines and two cubics meeting at a sharp peak:
//! `(0, 0)`, `(20, 0)`, `(20, 10)`, a cubic over `(18, 13)` and `(14, 15.5)` to the peak
//! `(10, 16)`, a cubic over `(6, 15.5)` and `(2, 13)` to `(0, 10)`. Both spline walls are
//! NURBS faces, so the ball corners at the peak touch two free faces and the top or bottom
//! plane (`corner::quadric_ball`, between two free faces).
//!
//! **Truth.** The profile is convex and every edge is rounded by 1, so the body is the prism
//! shrunk by 1 grown by the unit ball (as `spline_prism_rim`'s every-edge oracle):
//! `8 (A + L + pi) + 2 A + pi L / 2 + 4 pi / 3`, with `A` and `L` the area and perimeter of
//! the profile eroded by 1. Each side's parallel curve at 1 inside (`B' (1 - k)` its
//! derivative, `k` the signed curvature) runs between its crossings with its neighbours'
//! (Newton in the two parameters); the area by Green's `x dy - y dx` and the perimeter by
//! Simpson's rule over each parameter: 2758.0305593961 (to 1e-10 between 4000 and 8000
//! steps; a separate double check by the same sums at 20000 and 40000 steps agrees). The pin
//! builds 2758.0305593960566 (its 3x3 corners, 32 faces).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The profile's sides as cubic Bezier control points, counter-clockwise (a line as a
/// cubic with its inner points on it).
const SIDES: [[[f64; 2]; 4]; 5] = [
    [
        [0.0, 0.0],
        [20.0 / 3.0, 0.0],
        [40.0 / 3.0, 0.0],
        [20.0, 0.0],
    ],
    [
        [20.0, 0.0],
        [20.0, 10.0 / 3.0],
        [20.0, 20.0 / 3.0],
        [20.0, 10.0],
    ],
    [[20.0, 10.0], [18.0, 13.0], [14.0, 15.5], [10.0, 16.0]],
    [[10.0, 16.0], [6.0, 15.5], [2.0, 13.0], [0.0, 10.0]],
    [
        [0.0, 10.0],
        [0.0, 20.0 / 3.0],
        [0.0, 10.0 / 3.0],
        [0.0, 0.0],
    ],
];

/// Which sides are lines.
const LINE: [bool; 5] = [true, true, false, false, true];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The sharp prism, its two spline walls NURBS faces.
fn peak_prism() -> Brep {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let doc = Document::default();
    let segs = SIDES
        .iter()
        .zip(LINE)
        .map(|(c, line)| {
            if line {
                Segment::line(p(c[0]), p(c[3]))
            } else {
                Segment::Cubic {
                    start: p(c[0]),
                    c1: p(c[1]),
                    c2: p(c[2]),
                    end: p(c[3]),
                }
            }
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(10.0)), cx))
        .unwrap()
        .body
}

/// Side `c`'s parallel curve at `d` inside, at `t`: its point and derivative.
fn parallel(c: &[[f64; 2]; 4], t: f64, d: f64) -> ([f64; 2], [f64; 2]) {
    let u = 1.0 - t;
    let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
    let db = [
        -3.0 * u * u,
        3.0 * u * (u - 2.0 * t),
        3.0 * t * (2.0 * u - t),
        3.0 * t * t,
    ];
    let ddb = [6.0 * u, 6.0 * (t - 2.0 * u), 6.0 * (u - 2.0 * t), 6.0 * t];
    let (mut p, mut v, mut a) = ([0.0_f64; 2], [0.0_f64; 2], [0.0_f64; 2]);
    for k in 0..4 {
        for j in 0..2 {
            p[j] += b[k] * c[k][j];
            v[j] += db[k] * c[k][j];
            a[j] += ddb[k] * c[k][j];
        }
    }
    let s = fmath::hypot(v[0], v[1]);
    let curvature = (v[0] * a[1] - v[1] * a[0]) / (s * s * s);
    let stretch = 1.0 - d * curvature;
    (
        [p[0] - d * v[1] / s, p[1] + d * v[0] / s],
        [v[0] * stretch, v[1] * stretch],
    )
}

/// Where side `i`'s parallel curve at `d` crosses side `i + 1`'s: the parameters on each
/// (Newton from the sides' shared end).
fn crossing(i: usize, d: f64) -> (f64, f64) {
    let (a, b) = (&SIDES[i], &SIDES[(i + 1) % SIDES.len()]);
    let (mut t, mut s) = (1.0, 0.0);
    for _ in 0..60 {
        let ((p, dp), (q, dq)) = (parallel(a, t, d), parallel(b, s, d));
        let f = [p[0] - q[0], p[1] - q[1]];
        // columns dp and -dq
        let det = dp[0] * -dq[1] - -dq[0] * dp[1];
        let dt = (f[0] * -dq[1] - -dq[0] * f[1]) / det;
        let ds = (dp[0] * f[1] - f[0] * dp[1]) / det;
        t -= dt;
        s -= ds;
        if dt.abs() + ds.abs() < 1e-15 {
            break;
        }
    }
    (t, s)
}

/// The profile eroded by `d`: its area and perimeter, by Simpson's rule in `n` steps a side.
fn eroded(d: f64, n: u32) -> (f64, f64) {
    let (mut area, mut arc) = (0.0, 0.0);
    for (i, side) in SIDES.iter().enumerate() {
        let t0 = crossing((i + SIDES.len() - 1) % SIDES.len(), d).1;
        let t1 = crossing(i, d).0;
        let h = (t1 - t0) / f64::from(n);
        let simpson = |f: &dyn Fn(f64) -> f64| {
            let mut sum = f(t0) + f(t1);
            for k in 1..n {
                sum += if k % 2 == 1 { 4.0 } else { 2.0 } * f(t0 + h * f64::from(k));
            }
            sum * h / 3.0
        };
        area += simpson(&|t| {
            let (q, dq) = parallel(side, t, d);
            0.5 * (q[0] * dq[1] - q[1] * dq[0])
        });
        arc += simpson(&|t| {
            let dq = parallel(side, t, d).1;
            fmath::hypot(dq[0], dq[1])
        });
    }
    (area, arc)
}

/// The every-edge oracle (module docs).
fn every_edge_truth(n: u32) -> f64 {
    let (a, l) = eroded(1.0, n);
    8.0 * (a + l + PI) + 2.0 * a + PI * l / 2.0 + 4.0 * PI / 3.0
}

/// Every edge of the peak prism rounded by 1 is the shrunk prism grown by the unit ball, to
/// 1e-9 relative (scx is 1.1e-10 off, the spline walls' rounds fitted to the body's
/// tolerance; the round along the peak's edge alone is exact to the bit). Every one of the
/// ten corners is a sphere: the two at the peak are the balls between the two spline walls
/// and the top or bottom (before this they were refused, `ViaSetback` `NotPlanar`).
#[test]
fn a_spline_peak_prism_with_every_edge_rounded_is_the_shrunk_prism_grown_by_the_ball() {
    let want = every_edge_truth(8000);
    assert!(
        (want - every_edge_truth(4000)).abs() < 1e-10,
        "the oracle converges"
    );
    assert!(
        (want - 2_758.030_559_396_1).abs() < 1e-8,
        "the oracle: {want}"
    );
    let prism = peak_prism();
    let ask = BlendAsk {
        edges: prism.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let got = with_cx(|cx| blend(&prism, &[ask], cx)).unwrap().done.body;
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = vol(&got);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
    assert_eq!(got.faces().count(), 32, "as the pin");
    let spheres = got
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .count();
    assert_eq!(spheres, 10, "a sphere at each of the ten corners");
}
