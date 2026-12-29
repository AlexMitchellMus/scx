// Written for solidcorex. Apache-2.0.
//! The volume of a ball cut by an edge or a wall that passes a hair beside its poles, to the accuracy
//! asked and stated so (#2456, PF11784).
//!
//! Beside a pole a trim's angle turns by a quarter or half a round while its parameter moves by the
//! distance over the radius, and the angle is known no better than the coordinates' rounding over
//! that distance: `1e-7` for `2e-5` beside the poles of a ball of 10,000. The flux was
//! taken from the far pole, a whole meridian's for each part of that turn, and was off by up to `2.5e-8`
//! of the volume however fine the steps.
#![allow(clippy::disallowed_methods, clippy::unwrap_used)] // the closed forms

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// The accuracy asked.
const ASKED: f64 = 1e-9;

/// The poles' axis, and one square to it: along the world's, and off all of them.
const AXES: [(Vec3, Vec3); 2] = [
    (Vec3::Z, Vec3::X),
    (Vec3::new(0.768, -0.576, 0.28), Vec3::new(0.6, 0.8, 0.0)),
];

fn ball(r: f64, (z, x): (Vec3, Vec3)) -> Brep {
    let at = Frame::new(Point3::ORIGIN, z, x).unwrap();
    made::sphere(&at, Length::from_mm(r), &Document::default())
        .unwrap()
        .body
}

/// `op` of the two has the volume `want`, to what is asked, and says so.
fn holds(name: &str, pair: [&Brep; 2], op: BooleanOp, want: f64) -> Option<String> {
    holds_to(ASKED, name, pair, op, want)
}

fn holds_to(
    asked: f64,
    name: &str,
    [a, b]: [&Brep; 2],
    op: BooleanOp,
    want: f64,
) -> Option<String> {
    let doc = Document::default();
    let body = match boolean(a, b, op, &mut PlainCx::new().cx(&doc)) {
        Ok(done) => done.body,
        Err(e) => return Some(format!("{name} {op:?}: {e}")),
    };
    let spec = MassSpec::new(RelAccuracy::new(asked).unwrap());
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = mass(&body, &spec, &mut scratch, &mut budget, &Stop::new()).unwrap();
    let (off, stated) = (got.volume / want - 1.0, got.error.volume / want);
    let right = off.abs() <= asked && stated <= asked && off.abs() <= stated + 1e-14;
    (!right).then(|| format!("{name} {op:?}: off {off:e}, stated {stated:e}"))
}

/// The box `x > 0, y > g` cut from the ball, and common with it. What stays is half the ball and what of
/// the other half lies under `y = g`: `pi r^3 + pi g (r^2 / 2 - g^2 / 6)`.
#[test]
fn a_ball_notched_beside_its_poles_has_its_volume() {
    let mut bad = Vec::new();
    for (z, x) in AXES {
        for r in [10.0, 1e3, 1e4] {
            let ball = ball(r, (z, x));
            for g in [2e-5, 1e-4, 1e-3, 1.0] {
                let at = Frame::new(Point3::ORIGIN + z.cross(x) * g - z * (2.0 * r), z, x);
                let sides = [2.0 * r, 2.0 * r - g, 4.0 * r].map(Length::from_mm);
                let tool = made::block(&at.unwrap(), sides, &Document::default());
                let pair = [&ball, &tool.unwrap().body];
                let kept = PI * r * r * r + PI * g * (r * r / 2.0 - g * g / 6.0);
                let name = format!("notch r {r} g {g:e} z {z:?}");
                bad.extend(holds(&name, pair, BooleanOp::Subtract, kept));
                let rest = 4.0 * PI * r * r * r / 3.0 - kept;
                bad.extend(holds(&name, pair, BooleanOp::Intersect, rest));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// A round bar along the poles' axis whose wall passes `2e-5` beside both, the poles outside it and
/// inside.
///
/// The common part's volume over `r^3` is `4/3` of the integral over `f` of
/// `((1 - p^2)^1.5 - (1 - q^2)^1.5) df`, `p` and `q` where the ray at `f` from the axis enters the bar and leaves
/// it, for `f` from 0 to where it touches the bar; with the poles inside, `p = 0` and `f` to `pi`. By 40
/// Gauss points on panels that halve towards the hard end, checked on `2 pi / 3 - 8 / 9` for the bar
/// of half the radius through the poles.
#[test]
fn a_ball_with_a_bar_beside_its_poles_has_its_volume() {
    let mut bad = Vec::new();
    for (z, x) in AXES {
        for (r, part, g, common) in [
            (1e3, 0.3, 2e-5, 0.525_136_831_995_451_5),
            (1e3, 0.3, -2e-5, 0.525_136_839_523_620_2),
            (1e4, 0.3, 2e-5, 0.525_136_835_383_127_6),
            (1e4, 0.3, -2e-5, 0.525_136_836_135_944_4),
            (1e4, 0.5, 2e-5, 1.205_506_210_837_639_8),
            (1e4, 0.5, -2e-5, 1.205_506_216_170_973),
        ] {
            let ball = ball(r, (z, x));
            let at = Frame::new(Point3::ORIGIN + x * (part * r + g) - z * (2.0 * r), z, x);
            let sizes = [part * r, 4.0 * r].map(Length::from_mm);
            let bar = made::cylinder(&at.unwrap(), sizes[0], sizes[1], &Document::default());
            let pair = [&ball, &bar.unwrap().body];
            let name = format!("bar r {r} of {part} g {g:e} z {z:?}");
            let common = common * r * r * r;
            bad.extend(holds(&name, pair, BooleanOp::Intersect, common));
            let rest = 4.0 * PI * r * r * r / 3.0 - common;
            bad.extend(holds(&name, pair, BooleanOp::Subtract, rest));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// A wall `7e-6` beside the poles, nearer than the resolution: the edge meets them there, and the disc
/// between the two is the face's still. Left out, the side that holds both poles lacked `2 pi r g^2`,
/// `6e-12` of it.
#[test]
fn a_wall_nearer_the_poles_than_the_resolution_leaves_no_disc_out() {
    let (r, g) = (5.0, 7e-6);
    let mut bad = Vec::new();
    for (z, x) in AXES {
        let ball = ball(r, (z, x));
        for side in [x, -x] {
            // what stands past `g` along `side`
            let corner = Point3::ORIGIN + side * g - (z + side.cross(z)) * (2.0 * r);
            let at = Frame::new(corner, side, z).unwrap();
            let sides = [4.0 * r, 4.0 * r, 2.0 * r].map(Length::from_mm);
            let tool = made::block(&at, sides, &Document::default());
            let pair = [&ball, &tool.unwrap().body];
            let cap = PI * (r - g) * (r - g) * (2.0 * r + g) / 3.0;
            let name = format!("wall past {side:?}");
            bad.extend(holds_to(1e-12, &name, pair, BooleanOp::Intersect, cap));
            let rest = 4.0 * PI * r * r * r / 3.0 - cap;
            bad.extend(holds_to(1e-12, &name, pair, BooleanOp::Subtract, rest));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
