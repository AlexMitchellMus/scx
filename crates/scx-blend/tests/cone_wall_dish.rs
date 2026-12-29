// Written for solidcorex. Apache-2.0.
//! #2399 C. The round on the straight ruling reaches the corner of the front
//! near r = 0.72572 mm. At the other end the groove must still cut it short.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::blend;
use scx_brep::Brep;
use scx_brep::op::{Proofs, Settings};
use scx_check::{Class, Scope};

use crate::sc::b5::{round_ask, with_settings};
use crate::sc::{block, cut, edge_at, frame, mm, round, vol, with_cx};

/// Cut the groove and dish on z through (10, 0). Reflect the corner cut and
/// the first round in x = 10 to put the overflow at the other end of the edge.
fn grooved(mirror: bool) -> Brep {
    let at = |z| frame([10.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let groove = with_cx(|cx| {
        scx_make::cylinder(&at(-1.0), mm(2.0), mm(22.0), cx)
            .unwrap()
            .body
    });
    let dish = with_cx(|cx| {
        scx_make::cone(&at(13.0), [mm(2.0), mm(10.0)], mm(8.0), cx)
            .unwrap()
            .body
    });
    // The wedge starts on x + y = 3, or (20 - x) + y = 3.
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let (side, sign) = if mirror { (20.0, -1.0) } else { (0.0, 1.0) };
    let corner = frame(
        [side + sign * 1.5 - 5.0 * s, 1.5 + sign * 5.0 * s, -1.0],
        [0.0, 0.0, 1.0],
        [-sign * s, -s, 0.0],
    );
    let wedge = with_cx(|cx| {
        scx_make::block(&corner, [mm(10.0), mm(20.0), mm(22.0)], cx)
            .unwrap()
            .body
    });
    let b = block([0.0; 3], [20.0; 3]);
    let b = cut(&cut(&cut(&b, &groove), &wedge), &dish);
    round(&b, &[edge_at(&b, [side, 10.0, 20.0])], 6.0).unwrap()
}

/// Independent height integral (mm³). Measured from the groove axis towards
/// the picked side, the unrounded roof is min(20, 11 + hypot(x,y)). For
/// 0 <= y <= r, take the highest ball top at (x,y) with centre
/// (u, r, 11 + hypot(u,r) - sqrt(2) r). Integrate the loss up to the cone
/// contact, outside x² + y² = 4, from the starting volume 7319.572400211.
fn check(mirror: bool) {
    let b = grooved(mirror);
    let x = if mirror { 4.5 } else { 15.5 };
    let edge = edge_at(&b, [x, 0.0, 16.5]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        for (r, want) in [
            (0.72, 7_318.600_088_852),
            (0.73, 7_318.574_459_330),
            (0.8, 7_318.386_858_150),
        ] {
            let case = format!("mirror={mirror} {proofs:?} r={r}");
            let ask = round_ask(vec![edge], r);
            let result = with_settings(&settings, |cx| blend(&b, &[ask], cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            let body = &result.done.body;
            let found =
                with_settings(&settings, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
            assert!(
                found.class == Class::Solid && found.is_clean(),
                "{case}: {found:?}"
            );
            let got = vol(body);
            assert!((got - want).abs() < 1e-5, "{case}: {got} against {want}");
        }
    }
}

#[test]
fn the_dish_round_ends_on_the_groove_past_the_front_corner() {
    check(false);
}

#[test]
fn the_mirrored_dish_round_ends_on_the_groove_past_the_front_corner() {
    check(true);
}
