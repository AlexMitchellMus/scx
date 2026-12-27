// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers of the pin's repin-c36 range (58b1877ee3), as geometry: each result is
//! one solid that checks clean at Full, of the volume worked out here.
//!
//! - #41417: a chamfer along a plate's foot, wide enough to reach a pin that stands under it.
//! - #40117: every edge of a thin triangular plate rounded.
//! - #39628: a round or a chamfer along an edge that ends at a pocket, larger than the pocket is
//!   deep.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::b3::{
    block, chamfer, cut, cylinder, extrude_on, full_clean, p3, plane_xy, polygon, round_ask,
    round_or_chamfer, union, vol,
};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

#[track_caller]
fn holds(body: &Brep, want: f64, what: &str) {
    full_clean(body, what);
    let v = vol(body);
    // what the approximation of a net may move, 1e-5 over some hundred mm2
    assert!((v - want).abs() <= 1e-3, "{what}: {v}, want {want}");
}

/// Simpson's rule over `0..to`.
fn simpson(f: impl Fn(f64) -> f64, to: f64) -> f64 {
    let n = 4000_u32;
    let h = to / f64::from(n);
    (0..=n)
        .map(|i| {
            let w = match i {
                0 | 4000 => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * f(h * f64::from(i))
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// A plate 60 x 20 x 15 on a pin of 8. The chamfer's flat meets the pin's side: the pin keeps
/// what of it stands in the wedge.
#[test]
fn a_chamfer_wide_enough_to_reach_the_pin_under_the_plate() {
    let body = union(
        &block([-30.0, -10.0, 0.0], [30.0, 10.0, 15.0]),
        &cylinder([0.0, 0.0, -20.0], UP, 8.0, 21.0),
    );
    for wide in [4.0_f64, 5.0] {
        // the pin's slice `10 - 8 cos t` in from the side, under the slope's height there
        let kept = simpson(
            |t| {
                let deep = (wide - (10.0 - 8.0 * fmath::cos(t))).max(0.0);
                2.0 * 8.0 * fmath::sin(t) * deep * 8.0 * fmath::sin(t)
            },
            fmath::acos((10.0 - wide) / 8.0),
        );
        let want = 18000.0 + PI * 64.0 * 20.0 - (0.5 * wide * wide * 60.0 - kept);
        let got = chamfer(&body, &[p3(-25.0, -10.0, 0.0)], wide)
            .unwrap_or_else(|e| panic!("{wide}: {e:?}"));
        holds(&got, want, &format!("chamfer {wide}"));
    }
}

/// A right-angled plate 40 long, 10 thick and down to 8 wide: a ball rolled inside it leaves
/// the plate moved in by its radius, grown by the ball again (Steiner's formula).
#[test]
fn every_edge_of_a_thin_triangular_plate_rounds() {
    for wide in [20.0_f64, 12.0, 8.0] {
        let plate = extrude_on(
            &plane_xy(),
            polygon(&[[0.0, 0.0], [40.0, 0.0], [0.0, wide]]),
            vec![],
            0.0,
            10.0,
        );
        for r in [0.1_f64, 1.0] {
            let (area, round) = (20.0 * wide, 40.0 + wide + fmath::hypot(40.0, wide));
            let k = 1.0 - r * round / (2.0 * area);
            let (a, p, h) = (area * k * k, round * k, 10.0 - 2.0 * r);
            let want = a * h
                + (2.0 * a + p * h) * r
                + PI * r * r * (0.5 * p + h)
                + 4.0 / 3.0 * PI * r * r * r;
            let all = plate.edges().map(scx_brep::Edge::id).collect();
            let what = format!("{wide} wide, round {r}");
            let got = crate::sc::b3::blend(&plate, &[round_ask(all, r)])
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, want, &what);
        }
    }
}

/// A block whose top front edge ends at a half-round pocket of radius 5 cut from its top, `deep`
/// deep. At `y` behind the front the blend takes the height left over it, as far as the pocket's
/// wall, whatever the pocket's depth.
#[test]
fn a_blend_deeper_than_the_pocket_it_ends_at() {
    let bar = block([0.0; 3], [47.5, 17.5, 17.5]);
    for (r, deep) in [(3.0_f64, 4.0_f64), (3.0, 2.5), (3.0, 1.0), (4.0, 2.5)] {
        let body = cut(
            &bar,
            &cylinder([40.0, 0.0, 17.5 - deep], UP, 5.0, deep + 1.0),
        );
        for round in [true, false] {
            // y = r t^2 takes the root at the front out of the sum
            let taken = simpson(
                |t| {
                    let y = r * t * t;
                    let high = if round {
                        r - r * t * (2.0 - t * t).sqrt()
                    } else {
                        r - y
                    };
                    high * (40.0 - (25.0 - y * y).sqrt()) * 2.0 * r * t
                },
                1.0,
            );
            let want = 47.5 * 17.5 * 17.5 - 12.5 * PI * deep - taken;
            let what = format!("round {round}, {r} over a pocket {deep} deep");
            let got = round_or_chamfer(&body, &[p3(17.5, 0.0, 17.5)], r, round)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, want, &what);
        }
    }
}
