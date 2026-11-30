// Written for solidcorex. Apache-2.0.
//! The volume of two united balls a million millimetres out, on oblique frames (research 74 §83).
//!
//! A 5 mm ball and a 4 mm ball whose centres are 7 mm apart overlap in a lens; the union's
//! volume is `4/3 pi (5^3 + 4^3)` less the lens, `pi (R + r - d)^2 (d^2 + 2 d r - 3 r^2 +
//! 2 d R + 6 r R - 3 R^2) / (12 d)`, together `5120 pi / 21`. The balls' trims include the
//! intersection circle seen through each sphere's chart; summed about the world origin its
//! uv carried `eps 1e6` of rounding, `1e-10` of angle, and the step control gave up
//! (`StepControl`) on every oblique placement this far out.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn ball(frame: &Frame, at: Vec3, r: f64) -> Brep {
    let f = Frame::new(frame.origin() + at, *frame.z(), *frame.x()).unwrap();
    made::sphere(&f, Length::from_mm(r), &Document::default())
        .unwrap()
        .body
}

#[test]
fn far_oblique_balls_unite_to_their_closed_form_volume() {
    let doc = Document::default();
    let truth = 5120.0 * PI / 21.0;
    // The second centre is `(2, 3, 6)` from the first in the frame's axes: 7 mm.
    let (z, x) = (
        Vec3::new(0.3947, -0.0714, 0.9160),
        Vec3::new(0.9, 0.2, -0.38),
    );
    for at in [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(600_000.0, -800_000.0, 0.0),
        Point3::new(855_328.0, -335_558.0, -394_734.0),
        Point3::new(1_600_000.0, 200_000.0, 1_000_000.0),
    ] {
        let f = Frame::new(at, z, x).unwrap();
        let (fx, fy, fz) = (*f.x(), *f.y(), *f.z());
        let a = ball(&f, Vec3::new(0.0, 0.0, 0.0), 5.0);
        let b = ball(&f, fx * 2.0 + fy * 3.0 + fz * 6.0, 4.0);
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(&a, &b, BooleanOp::Union, &mut cx).unwrap().body;
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let accuracy = RelAccuracy::new(1e-9).unwrap();
        let v = scx_mass::volume(&body, accuracy, &mut scratch, &mut budget, &stop)
            .unwrap_or_else(|e| panic!("{at:?}: {e:?}"));
        // The centres' placement rounds each by `eps 1e6`, a relative `1e-11` of the radii.
        let off = (v.value - truth).abs();
        assert!(
            off <= v.error + 1e-9 * truth,
            "{at:?}: {v:?} against {truth}"
        );
        assert!(v.error <= 1e-9 * truth, "{at:?}: {v:?}");
    }
}
