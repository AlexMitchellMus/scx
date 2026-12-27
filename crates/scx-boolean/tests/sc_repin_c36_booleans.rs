// Written for solidcorex. Apache-2.0.
//! Booleans of the pin's repin-c36 range (58b1877ee3), as geometry: each result checks clean at
//! Full as one solid and has the volume worked out here, by hand or by a sum over levels.
//!
//! - #39948: a cylinder that passes a disc's rim by a hair.
//! - #41639: a groove round half a rod whose end lies a hair past the rod's seam.
//! - #39060: two boxes, turned, whose edges cross by a hair.
//! - #41570 and #41685: two rings that cross where one just clears the other's plane.
//! - #41626: a cylinder a hair wider than the bar whose top it lies in.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_boolean::BooleanOp::{self, Intersect, Subtract, Union};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;

use crate::sc::{clean, cuboid, frame, mm, rod, run, volume};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// `body` is one clean solid of the volume `want`, to `within` mm3.
#[track_caller]
fn holds(body: &Brep, want: f64, within: f64, what: &str) {
    clean(body, 1, what);
    let v = volume(body);
    assert!((v - want).abs() <= within, "{what}: {v}, want {want}");
}

/// The part of a disc of radius `r` past a chord `d` from its centre.
fn cap(r: f64, d: f64) -> f64 {
    if r <= 0.0 {
        return 0.0;
    }
    r * r * fmath::acos((d / r).clamp(-1.0, 1.0)) - d * (r * r - d * d).max(0.0).sqrt()
}

/// The box of `size` in the frame at `o` along `z`, its x axis `x`.
fn turned(o: [f64; 3], z: [f64; 3], x: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    scx_testkit::bodies::made::block(&frame(o, z, x), size.map(mm), &doc)
        .unwrap()
        .body
}

/// The post stands clear of the disc's rim by a hair less than nothing: 12 out, 13 wide, in a
/// disc of 25. What sticks out is under 1e-4 wide and the volumes are the concentric ones.
#[test]
fn a_post_past_a_disc_s_rim_by_a_hair() {
    let disc = rod([0.0; 3], UP, 25.0, 5.0);
    for past in [9.4e-11, 1e-8, 1e-6, 4e-6, 1e-5] {
        let post = rod([12.0 + past, 0.0, -2.0], UP, 13.0, 20.0);
        for (op, want) in [
            (Union, PI * (625.0 * 5.0 + 169.0 * 15.0)),
            (Subtract, PI * 5.0 * (625.0 - 169.0)),
            (Intersect, PI * 5.0 * 169.0),
        ] {
            let what = format!("{op:?} {past:e} past");
            holds(&run(&disc, &post, op), want, 2e-2, &what);
        }
    }
}

/// Half a ring, 18 to 24 round a rod of 20, its flat ends turned a hair about the axis.
#[test]
fn a_half_ring_s_groove_ends_a_hair_past_the_seam() {
    let bar = rod([0.0; 3], UP, 20.0, 30.0);
    let whole = run(
        &rod([0.0, 0.0, 5.0], UP, 24.0, 5.0),
        &rod([0.0, 0.0, 4.0], UP, 18.0, 7.0),
        Subtract,
    );
    let groove = 0.5 * PI * (400.0 - 324.0) * 5.0;
    let ring = 0.5 * PI * (576.0 - 324.0) * 5.0;
    let all = PI * 400.0 * 30.0;
    for past in [0.0, 9e-6, 1.5e-5, 2.1e-5, -1.5e-5] {
        let (s, c) = (fmath::sin(past / 20.0), fmath::cos(past / 20.0));
        let half = turned(
            [-30.0 * c, -30.0 * s, 0.0],
            UP,
            [c, s, 0.0],
            [60.0, 30.0, 30.0],
        );
        let part = run(&whole, &half, Intersect);
        for (op, want) in [
            (Subtract, all - groove),
            (Union, all + ring - groove),
            (Intersect, groove),
        ] {
            let what = format!("{op:?} {past:e} past");
            holds(&run(&bar, &part, op), want, want * 1e-7, &what);
        }
    }
}

/// Two boxes standing on an edge, the upper one's lowest edge `deep` under the lower one's
/// highest and square to it: what they share is under `deep`^3.
#[test]
fn two_box_edges_that_cross_by_a_hair() {
    const C: f64 = FRAC_1_SQRT_2;
    for turn in [0.0, 0.6131, 1.9] {
        let (u, v) = (
            [fmath::cos(turn), fmath::sin(turn)],
            [-fmath::sin(turn), fmath::cos(turn)],
        );
        // the lower box runs 40 along v and hangs under z = 0 by its edge
        let low = turned(
            [-20.0 * v[0], -20.0 * v[1], 0.0],
            [C * u[0], C * u[1], -C],
            [-C * u[0], -C * u[1], -C],
            [10.0, 40.0, 10.0],
        );
        for deep in [0.9e-5, 1.5e-5, 3e-5, 1e-4] {
            let high = turned(
                [15.0 * u[0], 15.0 * u[1], -deep],
                [C * v[0], C * v[1], C],
                [-u[0], -u[1], 0.0],
                [30.0, 10.0, 10.0],
            );
            let what = format!("turned {turn}, {deep:e} deep");
            let less = run(&low, &high, Subtract);
            holds(&less, 4000.0, 1e-4, &what);
        }
    }
}

/// What two level rings share, one of radii 10 and 3 at the origin, one of 15 and 5 at
/// `(5, y, z)`: at each level two flat rings, their overlap the four discs' lenses.
fn shared(y: f64, z: f64) -> f64 {
    let lens = |a: f64, b: f64, d: f64| {
        if a <= 0.0 || b <= 0.0 || d >= a + b {
            return 0.0;
        }
        if d <= (a - b).abs() {
            return PI * a.min(b) * a.min(b);
        }
        let q = (d * d + a * a - b * b) / (2.0 * d);
        cap(a, q) + cap(b, d - q)
    };
    let apart = fmath::hypot(5.0, y);
    let level = |h: f64| {
        let (a, b) = (9.0 - h * h, 25.0 - (h - z) * (h - z));
        if a <= 0.0 || b <= 0.0 {
            return 0.0;
        }
        let (a, b) = (a.sqrt(), b.sqrt());
        lens(10.0 + a, 15.0 + b, apart)
            - lens(10.0 - a, 15.0 + b, apart)
            - lens(10.0 + a, 15.0 - b, apart)
            + lens(10.0 - a, 15.0 - b, apart)
    };
    let (lo, hi) = ((z - 5.0).max(-3.0), (z + 5.0).min(3.0));
    let (mid, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
    // by the midpoint rule in the angle that takes the roots out at both ends
    let n = 40_000_u32;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let t = -FRAC_PI_2 + step * (f64::from(i) + 0.5);
            level(mid + half * fmath::sin(t)) * half * fmath::cos(t)
        })
        .sum::<f64>()
        * step
}

/// `a op b` and its Full check under Sample, the application's setting: a ring pair is a
/// general crossing, minutes under Prove.
#[track_caller]
fn sampled(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = scx_boolean::boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    let found = scx_check::check(&got, &mut cx, scx_check::Scope::Full).unwrap();
    assert_eq!(found.class, scx_check::Class::Solid, "{what}: {found:?}");
    assert!(found.list.is_empty(), "{what}: {found:?}");
    got
}

#[test]
fn two_level_rings_that_cross() {
    let doc = Document::default();
    let ring = |o: [f64; 3], big: f64, small: f64| {
        scx_testkit::bodies::made::torus(&frame(o, UP, [1.0, 0.0, 0.0]), mm(big), mm(small), &doc)
            .unwrap()
            .body
    };
    let one = ring([0.0; 3], 10.0, 3.0);
    let (v1, v2) = (2.0 * PI * PI * 90.0, 2.0 * PI * PI * 375.0);
    // (one position, some ten seconds an operation; the corpus holds a second, #41685)
    let (y, z) = (9.25, -5.0 + 3e-7);
    let two = ring([5.0, y, z], 15.0, 5.0);
    let both = shared(y, z);
    for (op, want) in [
        (Subtract, v1 - both),
        (Union, v1 + v2 - both),
        (Intersect, both),
    ] {
        let what = format!("{op:?} y {y} z {z}");
        let v = volume(&sampled(&one, &two, op, &what));
        assert!((v - want).abs() <= 1e-3, "{what}: {v}, want {want}");
    }
}

/// A bar 10 wide and 5 high, and a cylinder of 5 along it whose axis runs in its top, `over`
/// wider and `up` higher. Its lower half stands in the bar
/// and leaves a floor of `up` under it.
#[test]
fn a_cylinder_a_hair_wider_than_the_bar_it_lies_in() {
    let bar = cuboid([-5.0, -5.0, 0.0], [5.0, 5.0, 5.0]);
    for (over, up) in [(1e-7, 1e-4), (1e-6, 1e-3), (1e-7, 3e-4)] {
        let r = 5.0 + over;
        let round = rod([0.0, -15.0, 5.0 + up], [0.0, 1.0, 0.0], r, 30.0);
        // the disc under the bar's top, less the two slivers past its sides (under 1e-8)
        let both = 10.0 * cap(r, up);
        for (op, want) in [
            (Intersect, both),
            (Subtract, 500.0 - both),
            (Union, 500.0 + PI * r * r * 30.0 - both),
        ] {
            let what = format!("{op:?} {over:e} wider, {up:e} up");
            let got = run(&bar, &round, op);
            let v = volume(&got);
            assert!((v - want).abs() <= 2e-3, "{what}: {v}, want {want}");
            clean(&got, 1, &what);
        }
    }
}
