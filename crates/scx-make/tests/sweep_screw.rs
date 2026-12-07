// Written for solidcorex. Apache-2.0.
//! `CO24` (research 74) and BB2: a screw motion in `sweep_solid`. A screw whose whole advance
//! is within the resolution is the turn; a body bounded by planes is united with its front
//! pieces' screw prisms (the pin's prism route); any other is refused by name.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{
    Motion, Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, block, sphere,
    sweep_solid,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn boxed(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> Brep {
    let at = Frame::new(Point3::new(x[0], y[0], z[0]), Vec3::Z, Vec3::X).unwrap();
    block(
        &at,
        [mm(x[1] - x[0]), mm(y[1] - y[0]), mm(z[1] - z[0])],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn sweep(body: &Brep, motion: Motion) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(body, &motion, &mut cx)
}

fn screw(angle: f64, pitch: f64) -> Motion {
    Motion::Screw {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle,
        pitch,
    }
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_screw_with_no_advance_is_the_turn() {
    // The box 2 <= x <= 3, 0 <= y <= 1, 0 <= z <= 1 turned a quarter about z sweeps the
    // annular sector between radius 2 and sqrt(10) over the quarter, plus the box's corner
    // regions at both ends; the screw of pitch 0, and of a pitch whose advance over the quarter
    // is within the resolution, is that turn exactly.
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let quarter = core::f64::consts::FRAC_PI_2;
    let turned = sweep(
        &body,
        Motion::Turn {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            angle: quarter,
        },
    )
    .unwrap();
    let v = volume(&turned.body);
    for pitch in [0.0, 1e-9, -1e-9] {
        let s = sweep(&body, screw(quarter, pitch)).unwrap();
        assert_eq!(s.route, turned.route);
        assert!((volume(&s.body) - v).abs() <= 1e-9 * v, "pitch {pitch}");
    }
}

#[test]
fn a_screw_that_is_not_finite_or_has_no_axis_or_angle_is_refused() {
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let o = Point3::new(0.0, 0.0, 0.0);
    for (axis, angle, pitch) in [
        (Vec3::Z, 0.0, 1.0),
        (Vec3::ZERO, 1.0, 1.0),
        (Vec3::Z, f64::NAN, 1.0),
        (Vec3::Z, 1.0, f64::INFINITY),
        (Vec3::new(f64::NAN, 0.0, 1.0), 1.0, 1.0),
    ] {
        let e = sweep(
            &body,
            Motion::Screw {
                origin: o,
                axis,
                angle,
                pitch,
            },
        )
        .unwrap_err();
        assert!(
            matches!(e, SweepSolidError::Refused(SweepSolidRefusal::Screw { .. })),
            "{e:?}"
        );
        assert_eq!(e.name(), "sweep_solid_screw_motion");
    }
}

/// The pin's swept volume of the bbench bar (4 <= x <= 12, -8 <= y <= 8, -1 <= z <= 1)
/// screwed about z at pitch 6: `solidcore-ops` `swept_volume` at the pin, a valid body.
/// A screw about z commutes with a turn and a rise along it, so the bar's place at the
/// screw's start (turned and lowered in bbench) leaves the volume as it is.
fn bar_screwed(degrees: f64, pin: f64) {
    // its tip x = 4 has t . n = y, which runs from -8 to 8 across it: cut on y = 0
    let bar = boxed([4.0, 12.0], [-8.0, 8.0], [-1.0, 1.0]);
    let s = sweep(&bar, screw(degrees.to_radians(), 6.0)).unwrap();
    assert_eq!(s.route, Route::ScrewFaces);
    let v = volume(&s.body);
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} against the pin's {pin}");
}

#[test]
fn the_bar_screwed_partway_up_the_rod_has_the_pins_volume() {
    // bbench `square-bar-screwed-partway-up-rod`: from -120 to +600 degrees
    bar_screwed(720.0, 4_550.143_336_650_328);
}

#[test]
fn the_bar_screwed_through_the_rod_has_the_pins_volume() {
    // bbench `square-bar-screwed-through-rod`: from -90 to +1350 degrees
    bar_screwed(1440.0, 8_814.541_001_999_8);
}

/// The bar of [`bar_screwed`] moved to brep-bench's start by edits, as its runner does: turned
/// `start` degrees about z, then moved along z by the pitch's share of that turn.
fn bar_moved(start: f64, pitch: f64) -> Brep {
    let doc = doc();
    let bar = boxed([4.0, 12.0], [-8.0, 8.0], [-1.0, 1.0]);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, start.to_radians()).unwrap();
    let rise = Affine::translation(Vec3::new(0.0, 0.0, pitch * start / 360.0));
    let mut d = bar.edit();
    d.transform(&turn, &doc).unwrap();
    let bar = d.finish(&doc).map(|(b, _)| b).unwrap();
    let mut d = bar.edit();
    d.transform(&rise, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

#[test]
fn the_bar_moved_to_the_benchs_start_and_screwed_partway_has_the_pins_volume() {
    // bbench `square-bar-screwed-partway-up-rod` as its runner sets it: turned -120 degrees and
    // lowered by edits first, so its upright edges touch their neighbours' walls at the corners
    // only to the rounding. The pin (its swept_volume on the same start) builds
    // 4550.143336650328, valid.
    let s = sweep(&bar_moved(-120.0, 6.0), screw(720f64.to_radians(), 6.0)).unwrap();
    let v = volume(&s.body);
    let pin = 4_550.143_336_650_328;
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} against the pin's {pin}");
}

#[test]
fn a_curved_face_under_a_screw_is_refused_by_name() {
    let at = Frame::new(Point3::new(5.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at, mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let e = sweep(&ball, screw(1.0, 2.0)).unwrap_err();
    assert!(
        matches!(
            e,
            SweepSolidError::Unsupported(SweepSolidUnsupported::ScrewFace { .. })
        ),
        "{e:?}"
    );
    assert_eq!(e.name(), "sweep_solid_screw_face");
}

/// The flux closed form of a box swept by a screw about z whose helices each meet it in one
/// interval: its volume plus `angle` times the flux of the velocity per radian
/// `t(p) = z x p + c z` (`c = pitch / 2 pi`, both signed as the motion runs) out through its
/// faces where `t . n > 0`, each face's polygon clipped to that side (`t . n` is affine on a face).
fn flux_volume(x: [f64; 2], y: [f64; 2], z: [f64; 2], angle: f64, pitch: f64) -> f64 {
    let s = angle.signum();
    // a negative angle turns about -z, advancing pitch / 2 pi per radian along -z
    let c = s * pitch / core::f64::consts::TAU;
    let t = |p: Point3| Vec3::new(-p.y * s, p.x * s, c);
    let p = Point3::new;
    let faces: [([Point3; 4], Vec3); 6] = [
        (
            [
                p(x[0], y[0], z[0]),
                p(x[0], y[1], z[0]),
                p(x[0], y[1], z[1]),
                p(x[0], y[0], z[1]),
            ],
            -Vec3::X,
        ),
        (
            [
                p(x[1], y[0], z[0]),
                p(x[1], y[1], z[0]),
                p(x[1], y[1], z[1]),
                p(x[1], y[0], z[1]),
            ],
            Vec3::X,
        ),
        (
            [
                p(x[0], y[0], z[0]),
                p(x[1], y[0], z[0]),
                p(x[1], y[0], z[1]),
                p(x[0], y[0], z[1]),
            ],
            -Vec3::Y,
        ),
        (
            [
                p(x[0], y[1], z[0]),
                p(x[1], y[1], z[0]),
                p(x[1], y[1], z[1]),
                p(x[0], y[1], z[1]),
            ],
            Vec3::Y,
        ),
        (
            [
                p(x[0], y[0], z[0]),
                p(x[1], y[0], z[0]),
                p(x[1], y[1], z[0]),
                p(x[0], y[1], z[0]),
            ],
            -Vec3::Z,
        ),
        (
            [
                p(x[0], y[0], z[1]),
                p(x[1], y[0], z[1]),
                p(x[1], y[1], z[1]),
                p(x[0], y[1], z[1]),
            ],
            Vec3::Z,
        ),
    ];
    let mut flux = 0.0;
    for (ring, n) in faces {
        let f = |q: Point3| t(q).dot(n);
        // clip the ring to f >= 0
        let mut kept: Vec<Point3> = Vec::new();
        for i in 0..4 {
            let (a, b) = (ring[i], ring[(i + 1) % 4]);
            let (fa, fb) = (f(a), f(b));
            if fa >= 0.0 {
                kept.push(a);
            }
            if (fa > 0.0 && fb < 0.0) || (fa < 0.0 && fb > 0.0) {
                kept.push(a + (b - a) * (fa / (fa - fb)));
            }
        }
        // the integral of an affine f over a polygon: its area times f at the centroid
        for w in 1..kept.len().saturating_sub(1) {
            let (a, b, d) = (kept[0], kept[w], kept[w + 1]);
            let area = (b - a).cross(d - a).length() / 2.0;
            let g = Point3::new(
                (a.x + b.x + d.x) / 3.0,
                (a.y + b.y + d.y) / 3.0,
                (a.z + b.z + d.z) / 3.0,
            );
            flux += area * f(g);
        }
    }
    (x[1] - x[0]) * (y[1] - y[0]) * (z[1] - z[0]) + angle.abs() * flux
}

#[test]
fn a_box_screwed_either_way_has_the_flux_volume() {
    // A small box off the axis: each helix of a one-radian screw meets it in one interval,
    // so its swept volume is the closed form, for both senses of the turn and the advance.
    let (x, y, z) = ([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let body = boxed(x, y, z);
    for (angle, pitch) in [(1.0, 2.0), (-1.0, 2.0), (1.0, -2.0), (-1.0, -2.0)] {
        let s = sweep(&body, screw(angle, pitch)).unwrap();
        assert_eq!(s.route, Route::ScrewFaces);
        let (v, truth) = (volume(&s.body), flux_volume(x, y, z, angle, pitch));
        assert!(
            (v - truth).abs() <= 1e-7 * truth,
            "{angle} {pitch}: {v} against {truth}"
        );
    }
}

/// bbench `fine-thread-with-sharp-crests` as its runner sets it, over `turns` turns: the box
/// 4.5 <= x <= 12, -8 <= y <= 8, -0.45 <= z <= 0.45 turned -90 degrees about z and lowered a
/// quarter of the pitch 1, then screwed about z. The screw walls of a face's edges meeting at
/// a corner are nearly tangent along the corner's path (their normals are apart by about the
/// lift's angle), so the general tracer cannot follow those pairs.
fn fine_thread(turns: f64) -> f64 {
    let doc = doc();
    let bar = boxed([4.5, 12.0], [-8.0, 8.0], [-0.45, 0.45]);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, (-90f64).to_radians()).unwrap();
    let rise = Affine::translation(Vec3::new(0.0, 0.0, -0.25));
    let mut d = bar.edit();
    d.transform(&turn, &doc).unwrap();
    let bar = d.finish(&doc).map(|(b, _)| b).unwrap();
    let mut d = bar.edit();
    d.transform(&rise, &doc).unwrap();
    let bar = d.finish(&doc).map(|(b, _)| b).unwrap();
    let s = sweep(&bar, screw((360.0 * turns).to_radians(), 1.0)).unwrap();
    volume(&s.body)
}

/// BB2's last case: the 3-turn fine thread builds to the pin's volume (it was refused at the
/// imprint after 1845 s). About three minutes in release, nearly all one pcurve fit (a quartic
/// section on a twin wall): a declared slow-down, so it runs in CI's slow tier.
#[test]
#[ignore = "about 3 minutes in release (BB2 slow-down, one pcurve fit): CI's slow tier"]
fn the_fine_thread_over_three_turns_has_the_pins_volume() {
    // The pin (its swept_volume on the same start, 1080 degrees, rise 3) builds
    // 1960.9564199784556, valid.
    let v = fine_thread(3.0);
    let pin = 1_960.956_419_978_455_6;
    assert!((v - pin).abs() <= 1e-6 * pin, "{v} against the pin's {pin}");
}
