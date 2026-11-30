// Written for solidcorex. Apache-2.0.
//! Sections with no closed-form pcurve on a face (BO24), judged by closed forms and
//! quadrature.
//!
//! A sphere of radius `r` cut by a plane through its pole: the section is a circle that
//! ends on the pole, where the chart's angle has no value, so it has no exact pcurve and
//! is fitted. The plane `n . x = r cos a` with `n = (0, -sin a, cos a)` leaves a cap of
//! height `k = r (1 - cos a)` above it, of volume `pi k^2 (3 r - k) / 3`.
//!
//! Two cylinders of radius 1, along `x` and along `y` raised by `d`: the pieces of the
//! section join into a curve whose angle on a cylinder spans more than half a turn, which
//! has no exact pcurve; the pieces are kept as two edges. Their common part's slice at
//! height `z` is a rectangle of sides `2 sqrt(1 - (z - d)^2)` and `2 sqrt(1 - z^2)`.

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
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// `op` on `a` and `b`, the result held to the contract; its volume and work.
fn run(a: &Brep, b: &Brep, op: BooleanOp) -> (f64, u64) {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    let v = scx_mass::volume(
        &done.body,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, done.report.work)
}

fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want,
        "{what}: {got} against {want}"
    );
}

/// The block 20 x 20 x 10 below the plane `n . x = d`, `n = (0, -sin a, cos a)`.
fn below(a: f64, d: f64) -> Brep {
    let (s, c) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
    let z = Vec3::new(0.0, -s, c);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = z.cross(x);
    let o = Point3::new(0.0, 0.0, 0.0) + z * (d - 10.0) - x * 10.0 - y * 10.0;
    let f = Frame::new(o, z, x).unwrap();
    block(&f, [mm(20.0), mm(20.0), mm(10.0)], &Document::default())
        .unwrap()
        .body
}

#[test]
fn a_plane_through_a_sphere_pole_cuts_its_cap() {
    let r = 2.0;
    let doc = Document::default();
    let ball = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(r),
        &doc,
    )
    .unwrap()
    .body;
    for a in [0.3, 0.7] {
        let half = below(a, r * scx_num::fmath::cos(a));
        let k = r * (1.0 - scx_num::fmath::cos(a));
        let cap = PI * k * k * (3.0 * r - k) / 3.0;
        let whole = 4.0 * PI * r * r * r / 3.0;
        let what = |op: &str| format!("a {a} {op}");
        let (v, _) = run(&ball, &half, BooleanOp::Subtract);
        close(v, cap, 1e-7, &what("subtract"));
        let (v, _) = run(&ball, &half, BooleanOp::Intersect);
        close(v, whole - cap, 1e-7, &what("intersect"));
        let (v, _) = run(&ball, &half, BooleanOp::Union);
        close(v, 4000.0 + cap, 1e-7, &what("union"));
    }
}

/// The common volume of the two cylinders of radius 1 (`b` raised by `d`), over
/// `z = m - h cos t` on `[d - 1, 1]` (`m` its middle, `h` its half): both square roots
/// are then smooth in `t`, so Simpson's rule converges fast.
fn common(d: f64) -> f64 {
    let (lo, hi) = (d - 1.0, 1.0);
    let (m, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
    let n = 4096;
    let dt = PI / f64::from(n);
    let f = |t: f64| {
        let z = m - h * scx_num::fmath::cos(t);
        let w = (1.0 - (z - d) * (z - d)).max(0.0).sqrt();
        let l = (1.0 - z * z).max(0.0).sqrt();
        4.0 * w * l * h * scx_num::fmath::sin(t)
    };
    let inner: f64 = (1..n)
        .map(|k| {
            let w = if k % 2 == 1 { 4.0 } else { 2.0 };
            w * f(dt * f64::from(k))
        })
        .sum();
    (f(0.0) + f(PI) + inner) * dt / 3.0
}

#[test]
fn equal_cylinders_with_offset_axes_meet_quadrature() {
    let (l, d) = (6.0, 0.3);
    let doc = Document::default();
    let hints: [([f64; 3], [f64; 3]); 4] = [
        ([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]),
        ([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        ([0.0, 0.6, 0.8], [0.8, 0.0, 0.6]),
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
    ];
    let both = common(d);
    for (h, (xa, xb)) in hints.into_iter().enumerate() {
        let a = cylinder(
            &frame([-l / 2.0, 0.0, 0.0], [1.0, 0.0, 0.0], xa),
            mm(1.0),
            mm(l),
            &doc,
        )
        .unwrap()
        .body;
        let b = cylinder(
            &frame([0.0, -l / 2.0, d], [0.0, 1.0, 0.0], xb),
            mm(1.0),
            mm(l),
            &doc,
        )
        .unwrap()
        .body;
        let (v, _) = run(&a, &b, BooleanOp::Intersect);
        close(v, both, 1e-5, &format!("hint {h} intersect"));
    }
}
