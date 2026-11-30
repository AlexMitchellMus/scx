// Written for solidcorex. Apache-2.0.
//! The PR2 offset operands `boolean` refused before BO29 (research 81 §61, research 75
//! "BO29 as built"), judged by closed forms.
//!
//! - A cone of radius 100 to `100 - 200 tan 18°` over 200, less a cylinder of radius 5 at
//!   32 from its axis from `z = 150` through the top. The hole breaks through the cone's
//!   side where the cone's radius `R(z) = 100 - z tan 18°` drops below 37, so the volume is
//!   the frustum's less the integral of the lens the two discs share at each height (the
//!   whole disc below `R(z) = 37`). The cone-cylinder section was refused `Uncertified`:
//!   the field side's chord bound charged the cone's curvature along `u` (in turns) to the
//!   step along its straight `v`.
//! - The countersunk block: a 40 x 30 x 16 block less a hole of radius 2, a counterbore of
//!   radius 4 and depth 4.5, and a cone from radius `b` at the counterbore's ceiling to 2
//!   over 2. With `b = 3.99` the cone's base lies on the ceiling inside it, leaving a ring
//!   0.01 wide; the classification found no point inside that ring (its 16-chord polygons
//!   cross) and was refused `Classify`. The volume is `19200 - 64 pi - 54 pi - (2 pi (b^2 +
//!   2b + 4) / 3 - 8 pi)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn bx(o: [f64; 3], s: [f64; 3]) -> Brep {
    block(&at(o), s.map(mm), &Document::default()).unwrap().body
}

fn cyl(o: [f64; 3], r: f64, h: f64) -> Brep {
    cylinder(&at(o), mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn con(o: [f64; 3], r0: f64, r1: f64, h: f64) -> Brep {
    cone(&at(o), [mm(r0), mm(r1)], mm(h), &Document::default())
        .unwrap()
        .body
}

/// `a - b`, checked against the body contract.
fn sub(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("subtract: {e:?}"))
        .body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: {got} against {want}"
    );
}

/// The area two discs of radii `a` and `b` with centres `d` apart share.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        let m = a.min(b);
        return PI * m * m;
    }
    let alpha = fmath::acos((d * d + a * a - b * b) / (2.0 * d * a));
    let beta = fmath::acos((d * d + b * b - a * a) / (2.0 * d * b));
    let kite = ((-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b)).sqrt();
    a * a * alpha + b * b * beta - 0.5 * kite
}

/// Composite Gauss-Legendre (five points) of `f` over `[a, b]` in `n` pieces.
fn integral(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    let x = [
        0.0,
        0.538_469_310_105_683_1,
        -0.538_469_310_105_683_1,
        0.906_179_845_938_664,
        -0.906_179_845_938_664,
    ];
    let w = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let h = (b - a) / n as f64;
    (0..n)
        .map(|i| {
            let m = a + (i as f64 + 0.5) * h;
            x.iter()
                .zip(w)
                .map(|(&x, w)| w * f(m + 0.5 * h * x))
                .sum::<f64>()
                * 0.5
                * h
        })
        .sum()
}

#[test]
fn a_cone_less_an_off_axis_cylinder_through_its_side_and_top() {
    let tan = fmath::tan(18.0_f64.to_radians());
    let top = 100.0 - 200.0 * tan;
    let (c, s) = (
        fmath::cos(85.0_f64.to_radians()),
        fmath::sin(85.0_f64.to_radians()),
    );
    let body = sub(
        &con([0.0; 3], 100.0, top, 200.0),
        &cyl([32.0 * c, 32.0 * s, 150.0], 5.0, 51.0),
    );
    let frustum = PI * 200.0 / 3.0 * (100.0 * 100.0 + 100.0 * top + top * top);
    // The hole's disc lies wholly inside the cone's section below `R(z) = 37`.
    let breaks = (100.0 - 37.0) / tan;
    let radius = |z: f64| 100.0 - z * tan;
    let want = frustum
        - PI * 25.0 * (breaks - 150.0)
        - integral(breaks, 200.0, 200, |z| lens(radius(z), 5.0, 32.0));
    near(volume(&body), want, "volume");
}

fn countersunk(base: f64) -> Brep {
    let b = bx([-20.0, -15.0, -3.0], [40.0, 30.0, 16.0]);
    let b = sub(&b, &cyl([0.0, 0.0, -5.0], 2.0, 20.0));
    let b = sub(&b, &cyl([0.0, 0.0, -3.0], 4.0, 4.5));
    sub(&b, &con([0.0, 0.0, 1.5], base, 2.0, 2.0))
}

fn countersunk_volume(b: f64) -> f64 {
    19200.0 - 64.0 * PI - 54.0 * PI - (2.0 * PI * (b * b + 2.0 * b + 4.0) / 3.0 - 8.0 * PI)
}

#[test]
fn a_countersink_whose_cone_leaves_a_thin_ring_on_the_counterbores_ceiling() {
    for base in [4.0, 3.99, 3.999] {
        near(
            volume(&countersunk(base)),
            countersunk_volume(base),
            &format!("base {base}"),
        );
    }
}
