// Written for solidcorex. Apache-2.0.
//! Truth tests for conic inversion (research 83, TV14; 02 §8.5): a point of a curve inverts to
//! its own parameter, even where the arc is shorter than the angular tolerance. No number is
//! read from the pin or from an earlier run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_curve::Ellipse;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;

/// An ellipse of semi-axes 70.9232 and 16 and an arc of `7e-5` degrees from `-10` degrees: each
/// of four points on the arc inverts, inside the arc's domain, to its own angle (an inversion
/// that read the start of the arc for all four would return `-10` degrees four times).
#[test]
fn each_point_of_a_very_short_arc_inverts_to_itself() {
    let e = Ellipse::new(
        Frame::WORLD,
        Length::from_mm(70.9232),
        Length::from_mm(16.0),
        Sense::Forward,
    )
    .unwrap();
    let (d0, d1) = ((-10.0_f64).to_radians(), (-10.0 + 7.0e-5_f64).to_radians());
    let domain = Extent1d::new(d0, d1).unwrap();
    for f in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let t = d0 + f * (d1 - d0);
        let inv = e.invert(e.point(t), Some(&domain));
        let foot = inv.foot();
        assert!(
            (foot.at - t).abs() <= 1e-12,
            "fraction {f}: {} against {t}",
            foot.at
        );
        assert!(foot.distance <= 1e-12, "fraction {f}: {}", foot.distance);
    }
    // and the whole turn inverts every point to its own angle, to rounding
    for i in 0..360 {
        let t = (f64::from(i) + 0.5).to_radians();
        let foot = *e.invert(e.point(t), None).foot();
        let back = e.point(foot.at);
        assert!(
            (back - e.point(t)).length() <= 1e-9,
            "{i}: {} against {t}",
            foot.at
        );
    }
}
