// Written for solidcorex. Apache-2.0.
//! A half cone whose apex lies on its cut plane, shelled and with its cut moved in (research
//! 80 `OF16`): the cone's pole leaves the body, so its collapsed edge goes and the two
//! generators on the cut become one section. Closed-form volume, the checker's `Solid` and
//! equal record bytes on a second run.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}
fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}
fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

/// The cone of base radius 3 and height 5 on z = 0, less everything at y < 0: its apex
/// (0, 0, 5) lies on the cut plane y = 0.
fn half_cone() -> Brep {
    let d = Document::default();
    let cone = scx_make::cone(
        &at([0.0; 3]),
        [mm(3.0), mm(0.0)],
        mm(5.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    let cut = scx_make::block(
        &at([-4.0, -4.0, -1.0]),
        [8.0, 4.0, 7.0].map(mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&cone, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn the_cut(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().y.abs() > 0.9,
            _ => false,
        })
        .unwrap()
        .id()
}

/// `F` with `F'(r) = r^2 acos(a / r) - a sqrt(r^2 - a^2)`, the area of the disc of radius `r`
/// beyond a chord at distance `a`.
fn cap_integral(r: f64, a: f64) -> f64 {
    let s = (r * r - a * a).max(0.0).sqrt();
    r * r * r / 3.0 * fmath::acos(a / r) - 2.0 * a / 3.0 * r * s
        + a * a * a / 3.0 * fmath::ln(r + s)
}

/// The volume of the cone with radius `r0 - 0.6 z` beyond the plane y = `a`, from z = `z0` up:
/// the cap areas integrated over z, where `dr = -0.6 dz`.
fn beyond(r0: f64, z0: f64, a: f64) -> f64 {
    (cap_integral(r0 - 0.6 * z0, a) - cap_integral(a, a)) / 0.6
}

fn holds(made: &Brep, again: &Brep, want: f64, what: &str) {
    let v = vol(made);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{what}: volume {v} != {want}"
    );
    let class = with_cx(|cx| scx_check::check(made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
    assert_eq!(
        scx_record::encode(made).unwrap(),
        scx_record::encode(again).unwrap(),
        "{what}"
    );
}

#[test]
fn a_half_cone_with_its_apex_on_the_cut_shells() {
    // Walls 0.3 in from every face: the cavity is the cone of radius 3 - 0.3 sqrt(1.36) at
    // z = 0.3 (the slant face moved in along its normal) beyond y = 0.3, from z = 0.3 up. Its
    // apex lies past y = 0.3 on the air side, so the cavity has no pole.
    let b = half_cone();
    assert!((vol(&b) - 7.5 * PI).abs() <= 1e-9 * 7.5 * PI);
    let t = 0.3;
    let run = || {
        with_cx(|cx| shell(&b, &[], mm(-t), Join::Extend, cx))
            .unwrap()
            .body
    };
    let want = 7.5 * PI - beyond(3.0 - t * 1.36_f64.sqrt(), t, t);
    holds(&run(), &run(), want, "shell 0.3");
}

#[test]
fn a_half_cones_cut_moved_in_leaves_its_apex_off_the_body() {
    // The cut moved 0.3 in: the cone beyond y = 0.3, whose apex (0, 0, 5) is no point of it.
    let b = half_cone();
    let cut = the_cut(&b);
    let run = || {
        with_cx(|cx| offset_faces(&b, &[(cut, mm(-0.3))], Join::Extend, cx))
            .unwrap()
            .body
    };
    holds(&run(), &run(), beyond(3.0, 0.0, 0.3), "cut -0.3");
}

#[test]
fn a_half_cones_cut_moved_out_is_refused() {
    // The cut moved 0.3 out puts the apex on the material side of the new plane: the pole
    // would be a point inside the plane face, not a corner, and the moved body is not the cut
    // cone; still refused, by the collapsed edge.
    let b = half_cone();
    let cut = the_cut(&b);
    let made = with_cx(|cx| offset_faces(&b, &[(cut, mm(0.3))], Join::Extend, cx));
    assert!(made.is_err(), "{made:?}");
}
