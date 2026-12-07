// Written for solidcorex. Apache-2.0.
//! A prism 10 high on a profile of three lines and a cubic, `(0, 0)`, `(20, 0)`, `(20, 10)`, the
//! cubic over `(15, 16)` and `(5, 16)` to `(0, 10)` (its spline wall a NURBS face), its top rim
//! rounded by 1 (rows PF1934, PF1933).
//!
//! **Truth (PF1934).** The profile is convex and the end walls meet at sharp vertical edges,
//! so the rounds mitre at the corners: the body's section at height `9 + h` is the profile
//! eroded by `delta(h) = 1 - sqrt(1 - h^2)`, the region inside the cubic's parallel curve at
//! `delta` (its curvature radius is at least 11.9, so the parallel curve is a graph over x)
//! and the three lines' half-planes moved in by `delta`. Its area is integrated along the
//! parallel curve (Simpson over the cubic's parameter, its ends where it crosses the inset end
//! walls), and the area taken off over `h = sin(u)` by Gauss-Legendre in `u`: 13.0991897529
//! of the sharp prism's 2630, so 2616.9008102471 (converged to 1e-10 between 2000 and 4000
//! steps, 16 and 24 nodes). Steiner's polynomial `A - L delta + c delta^2` is not exact here
//! (the line-cubic corners add curvature terms of order `delta^3`; it gives 2616.90073). The
//! pin builds 2622.6633666444864, taking off 7.34: the pin is wrong,
//! `docs/12-solidcore-bugs.md` `spline-prism-top-rim-volume`.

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
use scx_surface::blend::Section;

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

/// The sharp spline prism.
fn spline_prism() -> Brep {
    let p = Point2::new;
    let doc = Document::default();
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
        Segment::Cubic {
            start: p(20.0, 10.0),
            c1: p(15.0, 16.0),
            c2: p(5.0, 16.0),
            end: p(0.0, 10.0),
        },
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(10.0)), cx))
        .unwrap()
        .body
}

/// `prism` with the edges `pick` keeps rounded by 1, in one ask.
fn rounded(prism: &Brep, pick: impl Fn(&Brep, &scx_brep::Edge) -> bool) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: prism
            .edges()
            .filter(|e| pick(prism, e))
            .map(scx_brep::Edge::id)
            .collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(prism, &[ask], cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The cubic's point and derivative at `t`.
fn cubic(t: f64) -> ([f64; 2], [f64; 2]) {
    let c = [[20.0, 10.0], [15.0, 16.0], [5.0, 16.0], [0.0, 10.0]];
    let u = 1.0 - t;
    let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
    let db = [
        -3.0 * u * u,
        3.0 * u * (u - 2.0 * t),
        3.0 * t * (2.0 * u - t),
        3.0 * t * t,
    ];
    let mut p = [0.0_f64; 2];
    let mut v = [0.0_f64; 2];
    for k in 0..4 {
        for j in 0..2 {
            p[j] += b[k] * c[k][j];
            v[j] += db[k] * c[k][j];
        }
    }
    (p, v)
}

/// The area of the profile eroded by `d`: under the cubic's parallel curve at `d` inside,
/// between `x = d` and `x = 20 - d`, above `y = d`, by Simpson's rule over the cubic's
/// parameter (`y dx`, `dx/dt` of the parallel curve in closed form: `x' (1 - d k)`, `k` the
/// signed curvature).
fn eroded_area(d: f64) -> f64 {
    let q = |t: f64| -> ([f64; 2], f64) {
        let (p, v) = cubic(t);
        let s = fmath::hypot(v[0], v[1]);
        // the second derivative, for the curvature
        let u = 1.0 - t;
        let c = [[20.0, 10.0], [15.0, 16.0], [5.0, 16.0], [0.0, 10.0]];
        let ddb = [6.0 * u, 6.0 * (t - 2.0 * u), 6.0 * (u - 2.0 * t), 6.0 * t];
        let mut a = [0.0_f64; 2];
        for k in 0..4 {
            for j in 0..2 {
                a[j] += ddb[k] * c[k][j];
            }
        }
        let curvature = (v[0] * a[1] - v[1] * a[0]) / (s * s * s);
        (
            [p[0] - d * v[1] / s, p[1] + d * v[0] / s],
            v[0] * (1.0 - d * curvature),
        )
    };
    let cross = |x: f64| -> f64 {
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if q(mid).0[0] > x {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let (t0, t1) = (cross(20.0 - d), cross(d));
    let n = 4000_u32;
    let h = (t1 - t0) / f64::from(n);
    let f = |t: f64| {
        let (p, dx) = q(t);
        p[1] * dx
    };
    let mut sum = f(t0) + f(t1);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(t0 + h * f64::from(i));
    }
    -sum * h / 3.0 - d * (20.0 - 2.0 * d)
}

/// The module's oracle: the sharp prism less the volume the round takes off, over the round's
/// height by 24-point Gauss-Legendre in `u` (`h = sin u`, `delta = 1 - cos u`).
fn top_rim_truth() -> f64 {
    let n = 24;
    // Gauss-Legendre nodes and weights on [-1, 1], by Newton on the Legendre polynomial
    let mut taken = 0.0;
    let full = eroded_area(0.0);
    for i in 1..=n {
        let mut x = fmath::cos(PI * (f64::from(i) - 0.25) / (f64::from(n) + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let kf = f64::from(k);
                (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
            }
            dp = f64::from(n) * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        let u = (x + 1.0) * PI / 4.0;
        taken += w * PI / 4.0 * (full - eroded_area(1.0 - fmath::cos(u))) * fmath::cos(u);
    }
    10.0 * full - taken
}

/// PF1934: the top rim rounded by 1 is a solid of the oracle's volume (to 1e-10 relative),
/// not the pin's 2622.6633666444864.
#[test]
fn a_spline_prism_s_top_rim_round_takes_off_the_eroded_profile() {
    let want = top_rim_truth();
    assert!(
        (want - 2_616.900_810_247).abs() < 1e-8,
        "the oracle: {want}"
    );
    let prism = spline_prism();
    assert!((vol(&prism) - 2630.0).abs() < 1e-9 * 2630.0);
    let got = rounded(&prism, |b, e| {
        e.geometry()
            .ends
            .iter()
            .all(|&v| (b.vertex(v).unwrap().point().z - 10.0).abs() < 1e-9)
    })
    .unwrap();
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = vol(&got);
    assert!((v - want).abs() <= 1e-10 * want, "{v} vs {want}");
}

/// PF1933: every edge rounded by 1 builds as the pin's (2599.4943393498).
#[test]
#[ignore = "PF1933"]
fn a_spline_prism_with_every_edge_rounded_builds() {
    let prism = spline_prism();
    let got = rounded(&prism, |_, _| true).unwrap();
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = vol(&got);
    assert!((v - 2_599.494_339_349_8).abs() <= 1e-6, "{v}");
}
