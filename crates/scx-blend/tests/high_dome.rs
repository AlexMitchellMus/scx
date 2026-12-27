// Written for solidcorex. Apache-2.0.
//! #744: use the tall spherical cap's surface again, in a cut and a foot round.

use core::f64::consts::PI;

use crate::sc::b3::{block, close, fillet, full_clean, mm, op, p3, plane_xy, vol, with_cx};
use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_local::{DomeShape, Profile, dome};
use scx_num::fmath;

// The sphere through the R5 rim at z = 10 and the apex at z = 110.
const R: f64 = (5.0 * 5.0 + 100.0 * 100.0) / 200.0;
const CENTRE: f64 = 110.0 - R;

#[allow(clippy::unwrap_used)] // Test fixture.
fn knob() -> Brep {
    let rod = with_cx(|cx| scx_make::cylinder(&plane_xy(), mm(5.0), mm(10.0), cx)).unwrap();
    let shape = DomeShape::Outward(Profile::Spherical);
    with_cx(|cx| dome(&rod.body, rod.faces.top, mm(100.0), shape, cx))
        .unwrap()
        .body
}

#[test]
fn cutting_the_dome_at_its_equator_leaves_a_hemisphere() {
    let above = block([-60.0, -60.0, CENTRE], [60.0, 60.0, 120.0]);
    let half = op(&knob(), &above, BooleanOp::Intersect);
    full_clean(&half, "cut at the equator");
    close(vol(&half), 2.0 * PI * R * R * R / 3.0, 1e-9, "hemisphere");
}

#[test]
fn a_round_at_the_foot_of_the_dome_fills_the_inside_corner() {
    let body = knob();
    let rounded = fillet(&body, &[p3(0.0, 5.0, 10.0)], 1.0).unwrap();
    full_clean(&rounded, "foot round");

    // The unit circle tangent to rod and ball has centre (6, z) in a
    // meridian, R + 1 from the ball centre. Its contact is b above z.
    let dz = ((R + 1.0) * (R + 1.0) - 36.0).sqrt();
    let z = CENTRE - dz;
    let b = dz / (R + 1.0);
    let h = 110.0 - (z + b);
    // Between contacts integrate (6 - sqrt(1 - t²))² from t = 0 to b.
    let band = 37.0 * b - b * b * b / 3.0 - 6.0 * (b * (1.0 - b * b).sqrt() + fmath::asin(b));
    let want = PI * (25.0 * z + band + h * h * (R - h / 3.0));
    let before = PI * (250.0 + 100.0 * (75.0 + 10000.0) / 6.0);
    close(
        vol(&rounded) - vol(&body),
        want - before,
        1e-6,
        "added ring",
    );
}
