// Written for solidcorex. Apache-2.0.
//! brep-bench's `singular/napkin-ring-poles-on-its-rims`: a ball of radius 5 about the origin
//! bored through along `z` by a cylinder of radius 3, the ball's poles at `(3, 0, 4)` and
//! `(-3, 0, -4)`, on the ring's rims (the circles of radius 3 at `z = +-4`). Each rim runs
//! through a pole tangent to the ball's seam meridian there, so the ring's sphere face passes
//! each pole twice: once round half a turn, once along the seam with no turn. Written with a
//! whole turn at that pass, the face wrapped round its poles twice and the draft did not
//! close. The ring's volume is `pi h^3 / 6` with `h = 2 sqrt(5^2 - 3^2) = 8`, its area
//! `2 pi (R + r) h`, wherever the bore's seam lies (through the upper pole or a quarter turn
//! from it, as the pin's runner turns it).

#![allow(missing_docs, clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, sphere};

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_ball_bored_with_its_poles_on_the_rims_is_the_napkin_ring() {
    let doc = Document::default();
    let ball = sphere(
        &Frame::new(Point3::ORIGIN, Vec3::new(0.6, 0.0, 0.8), Vec3::Y).unwrap(),
        Length::from_mm(5.0),
        &doc,
    )
    .unwrap()
    .body;
    let want = PI * 512.0 / 6.0; // pi h^3 / 6, h = 8
    // The bore's seam through the upper pole, then a quarter turn from it.
    for x in [Vec3::X, Vec3::Y] {
        let bore = cylinder(
            &Frame::new(Point3::new(0.0, 0.0, -6.0), Vec3::Z, x).unwrap(),
            Length::from_mm(3.0),
            Length::from_mm(12.0),
            &doc,
        )
        .unwrap()
        .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ring = boolean(&ball, &bore, BooleanOp::Subtract, &mut cx)
            .unwrap_or_else(|e| panic!("seam {x:?}: {e}"))
            .body;
        assert_eq!(
            ring.faces().count(),
            2,
            "seam {x:?}: one sphere face, one bore face"
        );
        let got = volume(&ring);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "seam {x:?}: volume {got}, want {want}"
        );
    }
}
