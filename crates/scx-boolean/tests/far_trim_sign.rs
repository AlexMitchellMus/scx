// Written for solidcorex. Apache-2.0.
//! The volume's sign of a body with rational trims, far from the origin (row PF10342).

#![allow(clippy::unwrap_used)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Contacts, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// A ball of radius 10 and a post of 5 that touch inside, each cut down to a block at the touch, and
/// the one less the other: its walls meet along rational quartics. Beside the origin and `1e5` out
/// (`x`, and less far in `y` and `z`) the check decides the shell's sign. Far out it ran to the
/// enclosure's cell cap and was refused.
#[test]
fn a_shell_with_rational_trims_far_out_has_a_sign() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let mm = Length::from_mm;
    for far in [0.0, 1e5] {
        let at = |a: f64, b: f64, c: f64| {
            let o = Point3::new(far + a, -0.7 * far + b, 0.3 * far + c);
            Frame::new(o, z, x).unwrap()
        };
        let ball = made::sphere(&at(0.0, 0.0, 0.0), mm(10.0), &doc);
        let post = made::cylinder(&at(5.0, 0.0, -15.0), mm(5.0), mm(30.0), &doc);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        // On one side of the touch, and with it inside.
        for low in [0.0, -1.0] {
            let block = made::block(&at(8.0, low, -1.0), [4.0, 1.0 - low, 2.0].map(mm), &doc);
            let block = block.unwrap().body;
            let mut part = |whole: &Brep| {
                let cut = boolean(whole, &block, BooleanOp::Intersect, &mut cx);
                cut.unwrap().body
            };
            let (one, two) = (
                part(&ball.as_ref().unwrap().body),
                part(&post.as_ref().unwrap().body),
            );
            let cut = boolean(&one, &two, BooleanOp::Subtract, &mut cx).unwrap();
            let held = scx_check::contract(&cut.body, &mut cx, Contacts::Radial);
            assert!(held.is_ok(), "{far}, from {low}: {:?}", held.err());
        }
    }
}
