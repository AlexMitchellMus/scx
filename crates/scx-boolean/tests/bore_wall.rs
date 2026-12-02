// Written for solidcorex. Apache-2.0.
//! A tube bored off centre, its wall thinner than the resolution along one line
//! (brep-bench `tangent/bore-a-micron-from-the-wall`, research 88 `BB1`).
//!
//! The bore of radius 4 runs within the 1e-5 resolution of the tube's wall of radius 5 along
//! the line `x = 5, y = 0`: the Boolean closes the wall there into an edge of four uses (two
//! solids' worth of wall touching along a line, D5, BO31). The body holds the closed form
//! `π(R² − r²)H` within the resolution, and [`manifold`] names the edge for a caller that
//! cannot take one (a STEP solid, which scx-step refuses by name). A wall above the
//! resolution is a manifold tube.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean, manifold};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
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

/// The tube less the bore on the axis `x = off, y = 0`, run past both ends.
fn bored(off: f64) -> Brep {
    let doc = Document::default();
    let a = zcyl([0.0; 3], R, H, doc);
    let b = zcyl([off, 0.0, -1.0], BORE, H + 2.0, doc);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&a, &b, BooleanOp::Subtract, &mut cx).unwrap().body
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
fn a_bore_a_micron_from_the_wall_touches_it_along_a_named_edge() {
    let want = PI * (R * R - BORE * BORE) * H;
    // A wall 1e-6 thick, under the 1e-5 resolution: four uses on the touch line.
    let thin = bored(R - BORE - 1e-6);
    let v = volume(&thin);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
    let edge = thin
        .edges()
        .find(|e| e.fins().len() == 4)
        .map(scx_brep::Edge::id);
    assert!(edge.is_some(), "the wall closes on the touch line");
    match manifold(&thin) {
        Err(BooleanError::Unsupported(BooleanUnsupported::NonManifold { at })) => {
            assert_eq!(Some(at), edge.map(scx_brep::Entity::Edge));
        }
        other => panic!("{other:?}"),
    }
    // A wall of 1e-4, above the resolution: a manifold tube of the same closed form.
    let wall = bored(R - BORE - 1e-4);
    manifold(&wall).unwrap();
    let v = volume(&wall);
    assert!((v - want).abs() <= 1e-9 * want, "{v} against {want}");
}
