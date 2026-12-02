// Written for solidcorex. Apache-2.0.
//! PT18: a tangent line the other solid covers is no contact of the result. Two cylinders
//! cross so that the cap of one is tangent to the wall of the other along a line, where the
//! wall's pieces beside the line all lie inside the first solid: the union passes over the
//! line, and the result is the closed-form volume (the pin's 1649 case, the line 1000 mm from
//! the origin there, here at the case's own placement).
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

#[test]
fn a_cap_tangent_to_a_wall_the_solid_covers_is_no_contact() {
    let doc = Document::default();
    // A: axis x, radius 5, x from 17.5 to 27.5 about (y, z) = (30, 7.5).
    let a = cylinder(
        &frame([17.5, 30.0, 7.5], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body;
    // B: axis y, radius 12.5, y from 30 to 35 about (x, z) = (17.5, 15). Its top cap y = 35
    // is tangent to A's wall along the line z = 7.5, and A's wall beside the line lies inside B.
    let b = cylinder(
        &frame([17.5, 30.0, 15.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(12.5),
        Length::from_mm(5.0),
        &doc,
    )
    .unwrap()
    .body;
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&a, &b, BooleanOp::Union, &mut cx).unwrap();
    let v = scx_mass::volume(
        &done.body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // V = Va + Vb - Vint = 3239.767 - 346.31 (the case's closed form, Simpson over z).
    assert!((v - 2893.458).abs() < 0.03, "{v}");
}
