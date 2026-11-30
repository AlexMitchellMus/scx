// Written for solidcorex. Apache-2.0.
//! The volumes of Booleans whose sections are a nodal pair's exact lobes (research 74 §82):
//! a ball of radius `R` about the origin and a post of radius `R / 2` along `z` about
//! `(R / 2, 0)`, which passes through the ball's centre and touches the sphere from inside
//! at `(R, 0, 0)`, so the walls meet in Viviani's figure eight with its node there.
//!
//! Hand-derived truth: the common part is the points over the post's disk `D`
//! (`rho <= R cos(theta)` in polar form about the origin) under the ball's height
//! `2 sqrt(R^2 - rho^2)`, so
//! `V = 2 int_{-pi/2}^{pi/2} int_0^{R cos theta} sqrt(R^2 - rho^2) rho d rho d theta
//!    = (2 / 3) R^3 int (1 - |sin theta|^3) d theta = (2 / 3) R^3 (pi - 4 / 3)`.
//! The cut is the ball's `4 pi R^3 / 3` less it, the union the ball and the post less it.
//! The sections are exact curves, so the volumes are judged to `1e-7` of the value, at
//! `R = 2` and `R = 2000`; each body passes the contract.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The ball of radius `big` and the post of radius `big / 2` through its centre (its seam
/// ruling on `+y`, away from the node), from `-1.5 big` for `3 big`.
fn pair(big: f64, doc: Document) -> (Brep, Brep) {
    let z = [0.0, 0.0, 1.0];
    let ball = made::sphere(
        &frame([0.0; 3], z, [1.0, 0.0, 0.0]),
        Length::from_mm(big),
        &doc,
    )
    .unwrap()
    .body;
    let post = made::cylinder(
        &frame([0.5 * big, 0.0, -1.5 * big], z, [0.0, 1.0, 0.0]),
        Length::from_mm(0.5 * big),
        Length::from_mm(3.0 * big),
        &doc,
    )
    .unwrap()
    .body;
    (ball, post)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body;
    scx_check::contract(&body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract: {e:?}"));
    body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn viviani_volumes_at_two_scales() {
    for big in [2.0, 2000.0] {
        let doc = Document::default();
        let (ball, post) = pair(big, doc);
        let cube = big * big * big;
        let common = 2.0 / 3.0 * cube * (PI - 4.0 / 3.0);
        let ball_v = 4.0 / 3.0 * PI * cube;
        let post_v = PI * 0.25 * big * big * 3.0 * big;
        for (op, want) in [
            (BooleanOp::Intersect, common),
            (BooleanOp::Subtract, ball_v - common),
            (BooleanOp::Union, ball_v + post_v - common),
        ] {
            let got = volume(&run(&ball, &post, op, doc));
            assert!(
                (got - want).abs() <= 1e-7 * want,
                "{op:?} at R = {big}: {got} against {want}"
            );
        }
    }
}
