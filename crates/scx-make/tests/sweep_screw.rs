// Written for solidcorex. Apache-2.0.
//! `CO24` (research 74): a screw motion in `sweep_solid`. A screw whose whole advance is within
//! the resolution is the turn; any other is checked face by face and refused by name, the
//! helicoidal walls last.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{
    Motion, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, block, sphere,
    sweep_solid,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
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

#[test]
fn a_face_the_screw_leads_on_part_of_is_refused_by_name() {
    // bbench `square-bar-screwed-through-rod`'s bar: its tip x = 4 has t . n = y, which runs
    // from -8 to 8 across it.
    let bar = boxed([4.0, 12.0], [-8.0, 8.0], [-1.0, 1.0]);
    let e = sweep(&bar, screw(1.0, 6.0)).unwrap_err();
    assert!(
        matches!(
            e,
            SweepSolidError::Unsupported(SweepSolidUnsupported::ScrewSplit { .. })
        ),
        "{e:?}"
    );
    assert_eq!(e.name(), "sweep_solid_screw_split");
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

#[test]
fn a_negative_screw_is_checked_as_the_positive_one_about_the_reversed_axis() {
    // The box's faces lead and trail as wholes either way round: refused at the walls.
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    for (angle, pitch) in [(1.0, 2.0), (-1.0, 2.0), (1.0, -2.0), (-1.0, -2.0)] {
        let e = sweep(&body, screw(angle, pitch)).unwrap_err();
        assert_eq!(
            e,
            SweepSolidError::Unsupported(SweepSolidUnsupported::Screw),
            "{angle} {pitch}"
        );
    }
}
