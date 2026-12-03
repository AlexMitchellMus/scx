// Written for solidcorex. Apache-2.0.
//! A tube bored off centre, its wall thinner than the resolution along one line
//! (brep-bench `tangent/bore-a-micron-from-the-wall`, research 88 `BB1`, `PF506`).
//!
//! The bore of radius 4 runs within the 1e-5 resolution of the tube's wall of radius 5 along
//! the line `x = 5, y = 0`, a wall 1e-6 thick there. No body of that resolution holds the
//! wall, and closing it into an edge of four fins (a body touching itself along the line)
//! would return a different solid from the exact one, a manifold tube: the subtraction is
//! refused as [`BooleanRefusal::ThinnerThanResolution`] at the two tangent faces. A finer
//! document builds the tube; a wall of nothing (the bore exactly tangent) is the four-fin
//! edge D5 has; a wall above the resolution is a manifold tube.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean, manifold};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

const R: f64 = 5.0;
const BORE: f64 = 4.0;
const H: f64 = 10.0;

fn zcyl(c: [f64; 3], r: f64, h: f64, doc: Document) -> Brep {
    let f = Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    cylinder(&f, Length::from_mm(r), Length::from_mm(h), &doc)
        .unwrap()
        .body
}

/// The tube less the bore on the axis `x = off, y = 0`, run past both ends, in `doc`.
fn bored(off: f64, doc: Document) -> Result<Brep, BooleanError> {
    let a = zcyl([0.0; 3], R, H, doc);
    let b = zcyl([off, 0.0, -1.0], BORE, H + 2.0, doc);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&a, &b, BooleanOp::Subtract, &mut cx).map(|d| d.body)
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_bore_a_micron_from_the_wall_is_refused_as_thinner_than_the_resolution() {
    let want = PI * (R * R - BORE * BORE) * H;
    let micron = R - BORE - 1e-6;
    // A wall 1e-6 thick, under the 1e-5 resolution: refused, not pinched to an edge.
    match bored(micron, Document::default()) {
        Err(BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })) => {}
        other => panic!("{other:?}"),
    }
    // Under a resolution of 1e-7 the wall is a manifold tube of the closed form.
    let fine = Document::with_resolution(Resolution::new(Length::from_mm(1e-7)).unwrap());
    let tube = bored(micron, fine).unwrap();
    manifold(&tube).unwrap();
    let v = volume(&tube);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
    // A wall of nothing, the bore exactly tangent: the walls touch along an edge of four
    // fins (D5, BO31).
    let touch = bored(R - BORE, Document::default()).unwrap();
    assert_eq!(touch.edges().filter(|e| e.fins().len() == 4).count(), 1);
    let v = volume(&touch);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
    // A wall of 1e-4, above the resolution: a manifold tube of the same closed form.
    let wall = bored(R - BORE - 1e-4, Document::default()).unwrap();
    manifold(&wall).unwrap();
    let v = volume(&wall);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
}
