// Written for solidcorex. Apache-2.0.
//! [`face_normal_angle`] against closed forms (the pin's #23138 ops cases on made bodies): a
//! block's faces, a cylinder's wall, a sphere cap, a bowl's two senses, and the whole
//! tube, sphere and torus the pin's one cone refuses.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::{BodyqError, BodyqRefusal, face_normal_angle};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::made::{block, bowl, cylinder, sphere, sphere_cap, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn angle(body: &Brep, face: FaceId, d: Vec3) -> Result<Option<[f64; 2]>, BodyqError> {
    face_normal_angle(body, face, d, &mut Budget::unlimited(), &Stop::new())
}

fn got(body: &Brep, face: FaceId, d: Vec3) -> [f64; 2] {
    angle(body, face, d)
        .unwrap()
        .unwrap_or_else(|| panic!("no interval from {d:?}"))
}

/// `[lo, hi]` holds `exact` and is within `slack` of it at both ends.
fn holds(i: [f64; 2], exact: [f64; 2], slack: f64) {
    assert!(
        (exact[0] - slack..=exact[0]).contains(&i[0])
            && (exact[1]..=exact[1] + slack).contains(&i[1]),
        "{i:?} against {exact:?}"
    );
}

/// The pin's block top: `0` from `+z` (a direction of any length), a quarter turn from
/// `+x`, `pi` from `-z`; none for a zero direction, a refusal for a NaN one or a face the
/// body does not have.
#[test]
fn a_block_s_top_has_one_normal() {
    let doc = Document::default();
    let m = block(&Frame::WORLD, [mm(1.0), mm(2.0), mm(3.0)], &doc).unwrap();
    let (b, top) = (&m.body, m.faces.top);
    let [lo, hi] = got(b, top, v(0.0, 0.0, 2.0));
    assert!(lo == 0.0 && hi <= 1e-9, "{lo} {hi}");
    holds(got(b, top, v(1.0, 0.0, 0.0)), [FRAC_PI_2, FRAC_PI_2], 1e-9);
    let [lo, hi] = got(b, top, v(0.0, 0.0, -1.0));
    assert!(lo >= PI - 1e-9 && hi == PI, "{lo} {hi}");
    // the bottom's normal is out of the material too: -z
    let [lo, hi] = got(b, m.faces.bottom, v(0.0, 0.0, -1.0));
    assert!(lo == 0.0 && hi <= 1e-9, "{lo} {hi}");
    assert_eq!(angle(b, top, v(0.0, 0.0, 0.0)).unwrap(), None);
    assert!(matches!(
        angle(b, top, v(f64::NAN, 0.0, 1.0)),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    ));
    assert!(matches!(
        angle(b, FaceId::from_raw(99), v(0.0, 0.0, 1.0)),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
}

/// A whole tube's normals turn every way square to its axis: `[0, pi]` across it, a
/// quarter turn along it, within `FINE_ANGLE` (the pin refuses the whole tube).
#[test]
fn a_whole_tube_is_proved() {
    let doc = Document::default();
    let m = cylinder(&Frame::WORLD, mm(40.0), mm(2.0), &doc).unwrap();
    assert_eq!(
        angle(&m.body, m.faces.wall, v(1.0, 0.0, 0.0)).unwrap(),
        Some([0.0, PI])
    );
    holds(
        got(&m.body, m.faces.wall, v(0.0, 0.0, 1.0)),
        [FRAC_PI_2, FRAC_PI_2],
        0.03,
    );
}

/// The pin's cap: the sphere of radius 5 beyond `y = sqrt 23` has its normals within
/// `acos(sqrt 23 / 5)` of `+y`; the interval ends within `0.06` above (the uv box's
/// corners off the cap are proved outside by its trim).
#[test]
fn a_sphere_cap_ends_at_its_rim() {
    let doc = Document::default();
    let off = 23.0_f64.sqrt();
    let m = sphere_cap(&Frame::WORLD, mm(5.0), mm(off), &doc).unwrap();
    let rim = fmath::acos(off / 5.0);
    holds(
        got(&m.body, m.faces.sphere, v(0.0, 1.0, 0.0)),
        [0.0, rim],
        0.06,
    );
    holds(
        got(&m.body, m.faces.sphere, v(0.0, -1.0, 0.0)),
        [PI - rim, PI],
        0.06,
    );
}

/// A bowl's outside (convex) and seat (concave) are the two senses of a lower hemisphere:
/// from `-z` the outside's normals are `0` to a quarter turn, the seat's a quarter turn to
/// `pi`; each holds its south pole, where only the sphere's radial cone is proved.
#[test]
fn a_bowl_s_two_hemispheres_face_apart() {
    let doc = Document::default();
    let m = bowl(&Frame::WORLD, mm(4.0), mm(5.0), &doc).unwrap();
    let down = v(0.0, 0.0, -1.0);
    holds(got(&m.body, m.faces.outside, down), [0.0, FRAC_PI_2], 0.06);
    holds(got(&m.body, m.faces.seat, down), [FRAC_PI_2, PI], 0.06);
}

/// A whole sphere and a whole torus have every normal: `[0, pi]` from any direction.
#[test]
fn whole_closed_surfaces_have_every_normal() {
    let doc = Document::default();
    let s = sphere(&Frame::WORLD, mm(5.0), &doc).unwrap();
    let t = torus(&Frame::WORLD, mm(10.0), mm(3.0), &doc).unwrap();
    for d in [v(0.0, 0.0, 1.0), v(1.0, 2.0, -0.5)] {
        assert_eq!(angle(&s.body, s.faces.face, d).unwrap(), Some([0.0, PI]));
        assert_eq!(angle(&t.body, t.faces.face, d).unwrap(), Some([0.0, PI]));
    }
}
