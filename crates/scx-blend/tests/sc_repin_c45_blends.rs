// Written for solidcorex. Apache-2.0.
//! Rounds of the pin's repin-c45 range (f6b321b9ce), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - #34413: the edge where a round wall touches a flat one and the air between them closes to
//!   nothing, rounded.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_num::fmath;
use scx_num::vector3d::Vec3;

use crate::sc::b3::{block, fillet, frame, mm, p3, union, with_cx};
use crate::sc_repin_c41_blends::holds;

/// The area between a flat line, a circle of radius `big` that touches it and a circle of radius
/// `small` that touches both, on the side where the gap closes: half the trapezium of the two
/// centres and their feet, less the sectors.
fn filled(big: f64, small: f64) -> f64 {
    let at = fmath::acos((big - small) / (big + small));
    let across = (4.0 * big * small).sqrt();
    0.5 * (across * (big + small) - big * big * at - small * small * (core::f64::consts::PI - at))
}

/// A plate with two arms and a round boss as high as the plate between them, which touches both:
/// the air between the boss and each arm narrows to a cusp at the touching line. A round there
/// fills the end of the cusp. The boss's seam stands in several places, on the picked edge too.
#[test]
fn a_round_fills_the_air_cusp_beside_a_boss() {
    let tall = 6.0;
    for big in [9.0_f64, 15.0] {
        let (left, wide, right) = (0.7 * big, big + 7.0, big + 9.0);
        let base = union(
            &block([0.0, -wide, 0.0], [right, wide, tall]),
            &block([-left, big, 0.0], [1.0, wide, tall]),
        );
        let base = union(&base, &block([-left, -wide, 0.0], [1.0, -big, tall]));
        let half_disc = 0.5 * core::f64::consts::PI * big * big;
        let plain = (2.0 * right * wide + 2.0 * left * (wide - big) + half_disc) * tall;
        for seam in [0.0_f64, 0.6131, 2.0, 90.0_f64.to_radians()] {
            let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
            let f = frame(p3(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), x);
            let boss = with_cx(|cx| scx_make::cylinder(&f, mm(big), mm(tall), cx))
                .unwrap()
                .body;
            let body = union(&base, &boss);
            holds(&body, plain, &format!("boss {big}, seam {seam}"));
            for r in [0.2, 0.9] {
                let what = format!("boss {big}, seam {seam}, round {r}");
                let fill = filled(big, r) * tall;
                let (up, down) = (p3(0.0, big, 3.0), p3(0.0, -big, 3.0));
                let one = fillet(&body, &[up], r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                holds(&one, plain + fill, &what);
                let two = fillet(&body, &[down, up], r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                holds(&two, plain + 2.0 * fill, &what);
            }
        }
    }
}
