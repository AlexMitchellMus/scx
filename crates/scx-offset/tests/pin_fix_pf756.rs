// Written for solidcorex. Apache-2.0.
//! The shells of #24728 (#18285): a frustum with a notch in its top rim, hollowed open at its
//! top, against its closed forms at every angle of the pin's test. Three took minutes before
//! pin-fix row PF756 (35 and 180 degrees, and 0 with the seams at +X), and 15 were refused
//! before PF87, for a seam that ends on the dip the notch cuts into the frustum's side
//! (PF87 moves it onto the rim), or a section past the cone's apex.
//! Nothing here bounds the work: `scx-surface`'s gap tests count PF756's.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

/// The frustum, r 25 at z = 0 to r 10 at z = 50, less a notch of r 1.2 from z = 40 up whose
/// axis is on the top rim `at` degrees round; both seams `seam` radians off +X.
fn notched_frustum(at: f64, seam: f64) -> Brep {
    let turned = |o: [f64; 3]| {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(cos(seam), sin(seam), 0.0),
        )
        .unwrap()
    };
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cone = scx_make::cone(
        &turned([0.0; 3]),
        [mm(25.0), mm(10.0)],
        mm(50.0),
        &mut plain.cx(&doc),
    );
    let a = at.to_radians();
    let foot = turned([10.0 * cos(a), 10.0 * sin(a), 40.0]);
    let notch = scx_make::cylinder(&foot, mm(1.2), mm(10.0), &mut plain.cx(&doc));
    let (cone, notch) = (cone.unwrap().body, notch.unwrap().body);
    with_cx(&Settings::new(), |cx| {
        boolean(&cone, &notch, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body
}

/// `∫ f` over `[a, b]` by Simpson's rule in `u`, `z = a + (b - a) u^2`: `f` may start as a
/// square root at `a`.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 4000;
    let g = |i: i32| {
        let u = f64::from(i) / f64::from(n);
        2.0 * u * f(a + (b - a) * u * u)
    };
    let inner: f64 = (1..n)
        .map(|i| g(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (b - a) * (g(0) + inner + g(n)) / (3.0 * f64::from(n))
}

/// Half the angle of the circle of radius `r` about the axis that a disc of radius `s`
/// whose centre is 10 off the axis covers.
fn covered(r: f64, s: f64) -> f64 {
    acos(((r * r + 100.0 - s * s) / (20.0 * r)).clamp(-1.0, 1.0))
}

/// Half the angle of that disc's rim outside the circle of radius `r`.
fn outside(r: f64, s: f64) -> f64 {
    acos(((r * r - 100.0 - s * s) / (20.0 * s)).clamp(-1.0, 1.0))
}

/// The area the disc shares with the circle's.
fn lens(r: f64, s: f64) -> f64 {
    let (a, b) = (covered(r, s), PI - outside(r, s));
    r * r * (a - sin(a) * cos(a)) + s * s * (b - sin(b) * cos(b))
}

/// The shell's volume and area at every angle: the body less the cavity, which is the
/// frustum moved in by 1 (its side by `sqrt 1.09` across, from z = 1 up) less the notch
/// grown by 1 (from z = 39 up).
fn closed_forms() -> (f64, f64) {
    let slant = 1.09_f64.sqrt();
    let side = |z: f64| 25.0 - 0.3 * z;
    let inner = |z: f64| side(z) - slant;
    let frustum = |h: f64, a: f64, b: f64| PI * h / 3.0 * (a * a + a * b + b * b);
    let lateral = |h: f64, a: f64, b: f64| PI * (a + b) * h * slant;
    // Where the grown notch reaches the moved side.
    let z0 = (25.0 - slant - 12.2) / 0.3;
    let (r1, r50) = (inner(1.0), inner(50.0));
    let body = frustum(50.0, 25.0, 10.0)
        - (PI * 1.44 * 6.0 + integral(46.0, 50.0, |z| lens(side(z), 1.2)));
    let cavity = frustum(49.0, r1, r50)
        - (PI * 4.84 * (z0 - 39.0) + integral(z0, 50.0, |z| lens(inner(z), 2.2)));
    let out = PI * 625.0 + lateral(50.0, 25.0, 10.0)
        - integral(46.0, 50.0, |z| {
            2.0 * slant * side(z) * covered(side(z), 1.2)
        })
        + PI * 1.44
        + 2.4 * PI * 10.0
        - integral(46.0, 50.0, |z| 2.4 * outside(side(z), 1.2));
    let cavity_faces = PI * r1 * r1 + lateral(49.0, r1, r50)
        - integral(z0, 50.0, |z| {
            2.0 * slant * inner(z) * covered(inner(z), 2.2)
        })
        + PI * 4.84
        + 4.4 * PI * 11.0
        - integral(z0, 50.0, |z| 4.4 * outside(inner(z), 2.2));
    let rim = (PI * 100.0 - lens(10.0, 1.2)) - (PI * r50 * r50 - lens(r50, 2.2));
    (body - cavity, out + cavity_faces + rim)
}

/// The frustum notched at each of `at` degrees, the seams `seam` radians off +X; the volume
/// and area integrated to `acc`, and within ten times that of the closed forms.
fn shells_to_its_closed_forms(seam: f64, at: &[f64], acc: f64) {
    let rel = |got: f64, want: f64| (got - want).abs() / want;
    let (v, s) = closed_forms();
    assert!(rel(v, 7_414.491_782_593_225) < 1e-11, "{v}");
    let mut fails = Vec::new();
    for &at in at {
        let body = notched_frustum(at, seam);
        let is_top = |f: &Surface| matches!(f, Surface::Plane(p) if (p.frame().origin().z - 50.0).abs() < 1e-9);
        let top: FaceId = body.faces().find(|f| is_top(f.surface())).unwrap().id();
        let done = with_cx(&Settings::new(), |cx| {
            shell(&body, &[top], mm(-1.0), Join::Extend, cx)
        });
        let done = match done {
            Ok(d) => d.body,
            Err(e) => {
                fails.push(format!("{seam} {at}: {e:?}"));
                continue;
            }
        };
        let class = with_cx(&Settings::new(), |cx| {
            scx_check::check(&done, cx, Scope::Import).unwrap().class
        });
        let within = RelAccuracy::new(acc).unwrap();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let got_v = volume(&done, within, &mut scratch, &mut Budget::unlimited(), &stop)
            .unwrap()
            .value;
        let got_s = area(&done, within, &mut scratch, &mut Budget::unlimited(), &stop)
            .unwrap()
            .value;
        println!(
            "{seam} {at}: {class:?} volume off {:e} area {got_s} want {s} off {:e}",
            rel(got_v, v),
            rel(got_s, s)
        );
        if class != Class::Solid || rel(got_v, v) > 10.0 * acc || rel(got_s, s) > 10.0 * acc {
            fails.push(format!("{seam} {at}: {class:?} {got_v} {got_s}"));
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// The accuracy the angles are measured to, but for three: 1e-10 costs several times the
/// shell.
const COARSE: f64 = 1e-7;

#[test]
fn a_frustum_notched_on_its_rim_shells_with_its_seams_at_x() {
    shells_to_its_closed_forms(0.0, &[0.0], 1e-10);
    shells_to_its_closed_forms(0.0, &[10.0, 30.0, 110.0, 250.0, 335.0], COARSE);
}

#[test]
fn a_frustum_notched_by_its_seam_shells() {
    shells_to_its_closed_forms(0.6131, &[2.0, 5.0, 10.0, 355.0], COARSE);
}

#[test]
fn a_frustum_notched_on_its_seam_shells() {
    shells_to_its_closed_forms(0.6131, &[35.0], 1e-10);
    shells_to_its_closed_forms(0.6131, &[20.0, 30.0, 45.0], COARSE);
}

#[test]
fn a_frustum_notched_past_its_seam_shells() {
    shells_to_its_closed_forms(0.6131, &[60.0, 80.0, 90.0], COARSE);
}

#[test]
fn a_frustum_notched_far_from_its_seam_shells() {
    shells_to_its_closed_forms(0.6131, &[180.0], 1e-10);
    shells_to_its_closed_forms(0.6131, &[135.0, 270.0, 290.0], COARSE);
}

/// Every angle of the pin's test to the pin's bar, 1e-9.
#[test]
#[ignore = "about 3 min in release: the volume and area of each angle to 1e-10"]
fn a_frustum_notched_on_its_rim_shells_alike_at_every_angle_round_its_axis() {
    shells_to_its_closed_forms(0.0, &[10.0, 30.0, 110.0, 250.0, 335.0], 1e-10);
    let seam = [
        2.0, 5.0, 10.0, 20.0, 30.0, 35.0, 45.0, 60.0, 80.0, 90.0, 135.0, 180.0, 270.0, 290.0, 355.0,
    ];
    shells_to_its_closed_forms(0.6131, &seam, 1e-10);
}

/// PF756 (TG52): the work of a whole shell, not one gap. The frustum notched at 35 and at 180
/// degrees with its seams 0.6131 off +X took minutes before (every span of the many-span edge
/// paid at every point of an arc); under a budget of `LIMIT` units for each sub-step of the
/// shell, which the settings carry, both are built, and the volume is the closed form's.
/// Nothing yet reports the work the gate charged (no op sums its sub-steps' budgets), so the
/// bound is the limit each step is allowed.
#[test]
fn a_notched_frustum_shells_within_a_counted_budget() {
    const LIMIT: u64 = 1_000_000;
    let (want, _) = closed_forms();
    for at in [35.0, 180.0] {
        let body = notched_frustum(at, 0.6131);
        let is_top = |f: &Surface| matches!(f, Surface::Plane(p) if (p.frame().origin().z - 50.0).abs() < 1e-9);
        let top: FaceId = body.faces().find(|f| is_top(f.surface())).unwrap().id();
        let settings = Settings::new().with_budget(LIMIT);
        let done = with_cx(&settings, |cx| {
            shell(&body, &[top], mm(-1.0), Join::Extend, cx)
        })
        .unwrap_or_else(|e| panic!("{at}: {e:?}"))
        .body;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let got = volume(
            &done,
            RelAccuracy::new(COARSE).unwrap(),
            &mut scratch,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        assert!(
            (got - want).abs() <= 10.0 * COARSE * want,
            "{at}: {got} {want}"
        );
    }
}
