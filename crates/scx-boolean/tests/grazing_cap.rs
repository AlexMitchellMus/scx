// Written for solidcorex. Apache-2.0.
//! `PT18b`: a cap circle grazing a box side a hair inside its tangent. A cylinder stands on
//! the box's bottom plane, its cap coincident with the box's bottom, and the box's side
//! `y = -r + 1e-7` cuts the cap circle a hair inside the tangent, so the circle runs on that
//! side's bottom edge from the box's corner to where it re-enters (`x = 1.6e-3`). The window
//! of the circle in the bottom face opens there, past the corner the merge holds; the piece
//! of the circle inside the bottom is carried to the corner along that straight edge, so the
//! bottom is cut into the cap's half and the rest, and the union builds with the closed-form
//! volume (the pin's fillets/20421 call 8, at the case's own placement).
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

#[test]
fn a_cap_circle_grazing_a_box_side_a_hair_inside_its_tangent_unites() {
    let doc = Document::default();
    let r = 12.5;
    let lo = -12.499_999_9;
    // A: radius 12.5, z from 0 to 50 about the origin, its seam at 0.6131 rad (the case's).
    let a = cylinder(
        &frame(
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.817_868_193_157_977_3, 0.575_405_612_260_173_8, 0.0],
        ),
        Length::from_mm(r),
        Length::from_mm(50.0),
        &doc,
    )
    .unwrap()
    .body;
    // B: x from 0 to 50, y from a hair above -12.5 to 12.5, z from 0 to 25.
    let b = block(
        &frame([0.0, lo, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [
            Length::from_mm(50.0),
            Length::from_mm(r - lo),
            Length::from_mm(25.0),
        ],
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
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // V = Va + Vb - Vint: the box holds the cylinder's x >= 0 half up to z = 25 (less a
    // sliver below y = lo of area about 1e-10).
    let want = PI * r * r * 50.0 + 50.0 * (r - lo) * 25.0 - PI * r * r / 2.0 * 25.0;
    assert!((v - want).abs() < 1e-6 * want, "{v} against {want}");
}
