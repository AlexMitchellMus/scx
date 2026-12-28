// Written for solidcorex. Apache-2.0.
//! PF10695: the ball's cap on a rod, higher than its rim radius, offset outward alone. The ball
//! grown meets the rod under the old rim, past the cap's net, so its meridian is continued there.
#![allow(clippy::expect_used, clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope, check};
use scx_local::{DomeShape, Profile, dome};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

/// A rod of radius 5 and height 10 under a cap 3, 7 and 13 times 5 high: at these heights the
/// apex stands off the axis by a rounding to the far side of it.
#[test]
fn a_high_cap_offset_outward_meets_the_rod_below_its_rim() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let (r, l, d) = (5.0_f64, 10.0, 0.5);
    for h in [15.0, 35.0, 65.0] {
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let rod = scx_make::cylinder(&Frame::WORLD, mm(r), mm(l), &mut cx).unwrap();
        let shape = DomeShape::Outward(Profile::Spherical);
        let body = dome(&rod.body, rod.faces.top, mm(h), shape, &mut cx)
            .unwrap()
            .body;
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap()
            .id();
        let grown = offset_faces(&body, &[(cap, mm(d))], Join::Extend, &mut cx)
            .unwrap_or_else(|e| panic!("height {h}: {e:?}"))
            .body;
        let found = check(&grown, &mut cx, Scope::Full).unwrap();
        assert!(
            found.is_clean() && found.class == Class::Solid,
            "height {h}"
        );
        // the ball of radius `big` about `(0, 0, centre)`, less the cap under the plane where it
        // meets the rod, `under` below its centre
        let ball = (r * r + h * h) / (2.0 * h);
        let (big, centre) = (ball + d, l + h - ball);
        let under = (big * big - r * r).sqrt();
        let high = big + under;
        let want = PI * r * r * (centre - under) + PI * high * high * (2.0 * big - under) / 3.0;
        let got = volume(
            &grown,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        assert!((got / want - 1.0).abs() < 1e-9, "height {h}: {got} {want}");
    }
}
