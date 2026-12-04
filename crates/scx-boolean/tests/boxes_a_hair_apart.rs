// Written for solidcorex. Apache-2.0.
//! Two equal blocks, the second turned by about 6e-6 rad and moved by about 1e-5
//! (brep-conformance `near-coincident-boxes-c645e38a040089e1`, `PF942`). Each face of one
//! lies within the resolution of the other's over part of it and crosses it along a line:
//! a box edge meets the other's face plane at a shallow angle, 1.19 mm from its end.
//!
//! The truth is the clipped-polygon route of `scx_testkit::recipe::convex`, which shares
//! nothing with the Boolean, checked against an exact rational calculation on the same
//! twelve planes (each face polygon clipped by the other block's planes in fractions):
//! intersection 505.725990701643, union 505.731830949693 (`data/boxes_a_hair_apart.py`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the truth the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::UnitVec3;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::analytic::Frame as Given;
use scx_testkit::bodies::made::block;
use scx_testkit::recipe::convex::{Hull, overlap};

const SIZE: [f64; 3] = [7.685332536139674, 8.590271177899252, 7.66034349155276];

fn frames() -> [Frame; 2] {
    let a = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let b = Frame::new(
        Point3::new(
            3.953_109_549_481_581_6e-6,
            6.647_551_698_435_45e-6,
            -1.142_051_176_250_547e-5,
        ),
        Vec3::new(
            -7.315_081_581_907_896e-6,
            3.885_566_226_660_978e-6,
            0.999_999_999_965_696,
        ),
        Vec3::new(
            0.999_999_999_957_548_7,
            -5.602_838_324_909_247e-6,
            7.315_103_352_049_47e-6,
        ),
    )
    .unwrap();
    [a, b]
}

fn body(f: &Frame, doc: Document) -> Brep {
    block(f, SIZE.map(Length::from_mm), &doc).unwrap().body
}

fn hull(f: &Frame) -> Hull {
    let v = |u: UnitVec3| {
        let u = u.as_vec();
        [u.x, u.y, u.z]
    };
    let o = f.origin();
    let given = Given {
        origin: [o.x, o.y, o.z],
        x: v(f.x()),
        y: v(f.y()),
        z: v(f.z()),
    };
    Hull::block(&given, SIZE)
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

/// The union and the intersection with `a` first, each through the contract, at the truth.
/// With `b` first, and in both differences, the near-coincident top faces are still decided
/// apart in different sections (`Seeds`, `Build`): one decision per such pair is PF941's.
#[test]
fn turned_a_hair_the_union_and_the_common_are_exact() {
    let doc = Document::default();
    let [fa, fb] = frames();
    let (a, b) = (body(&fa, doc), body(&fb, doc));
    let (ha, hb) = (hull(&fa), hull(&fb));
    let o = overlap(&ha, &hb).unwrap();
    let (common, _) = o.intersection();
    let (union, _) = o.union(&ha, &hb);
    // The clipped-polygon route agrees with the exact rational one, to its rounding where
    // planes 6e-6 rad apart are clipped against each other (8.9e-9, 1.8e-11 of the volume).
    assert!(
        (common / 505.725_990_701_643 - 1.0).abs() < 1e-10,
        "{common}"
    );
    assert!((union / 505.731_830_949_693 - 1.0).abs() < 1e-10, "{union}");
    for (op, want) in [(BooleanOp::Union, union), (BooleanOp::Intersect, common)] {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(&a, &b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
        let v = volume(&done.body);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{op:?}: {v} against {want}"
        );
    }
}
