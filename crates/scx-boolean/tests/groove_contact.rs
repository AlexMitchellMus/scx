// Written for solidcorex. Apache-2.0.
//! A half-round groove in a flange's end face whose inner lip opens into the bore by a hair
//! (#2385, review of #2389): the ring and the bore's wall meet in a loop some 0.01 to 0.1 mm wide,
//! cut in two by the end face through its turning points. There the closed form's points are off
//! by the root of the rounding, and where the cut fell 4e-10 mm beside the walk's vertex the curve
//! began with a span as short, square to the next: a kink, and the faces passing through each
//! other at it, on a body whose volume is right. Which offsets had it hung on their last digits.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, torus};

/// Offsets just past the inner contact, at 1 and at ten times the size: the first is the one a
/// longer step broke, those after it failed before.
const OFFSETS: [(f64, &[f64]); 2] = [
    (
        10.0,
        &[
            10.000_001_000_000_001,
            10.000_001,
            10.000_000_1,
            10.000_000_26,
            10.000_000_52,
            10.000_000_78,
            10.0,
        ],
    ),
    (1.0, &[1.000_000_13, 1.000_000_26]),
];

#[test]
fn a_groove_that_opens_by_a_hair_is_clean() {
    let (mm, doc) = (Length::from_mm, Document::default());
    let at = |x: f64, z: f64| Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Prove;
    for (size, offsets) in OFFSETS {
        // the ring's lower half, all of it in the wall but for the hair
        let want = size * size * size * PI * (8.0 * (18.0 * 18.0 - 9.0 * 9.0) - 4.0 * 12.0 * PI);
        for &offset in offsets {
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let disc = cylinder(&at(0.0, 0.0), mm(18.0 * size), mm(8.0 * size), &doc).unwrap();
            let bore = cylinder(&at(0.0, -size), mm(9.0 * size), mm(10.0 * size), &doc).unwrap();
            let ring = torus(
                &at(offset, 8.0 * size),
                mm(12.0 * size),
                mm(2.0 * size),
                &doc,
            )
            .unwrap();
            let flange = boolean(&disc.body, &bore.body, BooleanOp::Subtract, &mut cx).unwrap();
            let made = boolean(&flange.body, &ring.body, BooleanOp::Subtract, &mut cx).unwrap();
            let found = scx_check::check(&made.body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(found.is_clean(), "offset {offset:?}: {found:?}");
            let volume = scx_mass::volume(
                &made.body,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::new(50_000_000),
                &Stop::new(),
            )
            .unwrap();
            let off = (volume.value - want).abs();
            assert!(
                off <= volume.error + 1e-9 * want,
                "offset {offset:?}: {volume:?}"
            );
        }
    }
}
