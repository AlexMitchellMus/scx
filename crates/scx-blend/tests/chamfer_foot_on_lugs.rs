// Written for solidcorex. Apache-2.0.
//! A blend of a bore's rim whose foot lies on the top edges of lugs in that bore (row `PF9076`,
//! the pin's #37926): the foot is a whole circle and a lug's edge an arc of it, so the circle is
//! cut where the arc ends and the two are one edge there, between the blend and the lug. A lug
//! clear of the bore's seam is an inner loop of the bore, one across it part of the outer loop.
//!
//! **Truth.** The blend takes the same as with no lug, which only touches it: by Pappus
//! `2 pi (30 + d / 3) d^2 / 2` for the chamfer, and for the round of radius `r` its section
//! `(1 - pi / 4) r^2` about the centroid `r (10 - 3 pi) / (12 - 3 pi)` out from the corner.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{
    self, chain, common, cut, edge_at, extrude_xy, frame, polygon, rel, sound, union, vol, with_cx,
};

/// A tube of radii 30 and 40, 40 high, its seams at 35 degrees, with `n` lugs 20 degrees wide
/// from `from` degrees in its bore, their tops meeting the bore 2 under its rim.
fn lugged(n: u32, from: f64) -> Brep {
    let on = |t: f64| {
        let (s, c) = fmath::sin_cos(t.to_radians());
        [60.0 * c, 60.0 * s]
    };
    let [x, y] = on(35.0);
    let round = |z: f64, r: f64, h: f64| {
        let f = frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [x / 60.0, y / 60.0, 0.0]);
        with_cx(|cx| scx_make::cylinder(&f, sc::mm(r), sc::mm(h), cx))
            .unwrap()
            .body
    };
    let ring = sc::revolve_in(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&[
            [28.0, 36.5],
            [28.0, 33.0],
            [30.0, 31.0],
            [33.0, 31.0],
            [33.0, 38.0],
            [30.0, 38.0],
        ]),
    );
    let mut b = cut(&round(0.0, 40.0, 40.0), &round(-1.0, 30.0, 42.0));
    for i in 0..n {
        let a = from + 360.0 / f64::from(n) * f64::from(i);
        let part = extrude_xy(
            polygon(&[[0.0, 0.0], on(a), on(a + 20.0)]),
            vec![],
            -1.0,
            50.0,
        );
        b = union(&b, &common(&ring, &part));
    }
    b
}

#[test]
fn a_rim_s_blend_that_just_touches_the_lugs_in_the_bore_builds() {
    // across the seam, clear of it, from it, and three at once
    for (n, from) in [(1, 25.0), (1, 100.0), (1, 35.0), (3, 100.0)] {
        let b = lugged(n, from);
        let rim = chain(&b, &[edge_at(&b, [-30.0, 0.0, 40.0])]);
        let faces = b.faces().count();
        let built = |what: &str, made: Brep, want: f64| {
            let case = format!("{n} from {from}: {what}");
            sound(&case, &made);
            let took = vol(&b) - vol(&made);
            assert!(rel(took, want) < 1e-9, "{case}: took {took}, not {want}");
            assert_eq!(made.faces().count(), faces + 1, "{case}");
        };
        for d in [1.9, 1.99, 2.0] {
            let want = PI * (30.0 + d / 3.0) * d * d;
            built(
                &format!("chamfer {d}"),
                sc::chamfer(&b, &rim, d).unwrap(),
                want,
            );
        }
        let out = 2.0 * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let want = 2.0 * PI * (30.0 + out) * (4.0 - PI);
        built("round 2", sc::round(&b, &rim, 2.0).unwrap(), want);
        // past the tops it would run into the lugs
        for d in [2.01, 2.1] {
            assert!(sc::chamfer(&b, &rim, d).is_err(), "{n} from {from}: {d}");
        }
    }
}
