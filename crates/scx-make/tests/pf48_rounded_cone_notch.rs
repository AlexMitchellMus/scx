// Written for solidcorex. Apache-2.0.
//! PF48, the pin's #23829: a round notch within 2e-5 of the seam on a cone's rounded
//! rim cuts. The pin moved a vertex its Boolean had put on the round's seam onto the corner
//! its faces define, 3.5e-5 off the seam, and its seam test refused the result. scx's Boolean
//! moves no vertex after the fact; the cut builds, valid, at the closed-form volume.
//!
//! The rounded cone is turned from its profile (the frustum of radius 3 at z = 0 to 0.5 at
//! z = 1000 about +z, its top rim rounded r 0.05), its seam the half plane y = 0, x > 0, as the
//! pin's `solid.cone` and `solid.fillet` make it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods // the closed form is the test's own reference
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, ContractError};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::cylinder;

const R_BASE: f64 = 3.0;
const R_TOP: f64 = 0.5;
const HEIGHT: f64 = 1000.0;
const ROUND: f64 = 0.05;
const NOTCH: f64 = 0.06;
const DEPTH: f64 = 0.5;

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The cone's slope, the round's centre circle (radius `rc` at height `zc`) and where it meets
/// the cone (radius `rt` at height `zt`): the centre lies `ROUND` from the top and the cone.
fn round_at() -> (f64, f64, f64, f64) {
    let slope = (R_BASE - R_TOP) / HEIGHT;
    let norm = 1.0_f64.hypot(slope);
    let zc = HEIGHT - ROUND;
    let rc = R_TOP + slope * ROUND - ROUND * norm;
    (rc, zc, rc + ROUND / norm, zc + ROUND * slope / norm)
}

/// The rounded frustum, turned about +z from its profile in the plane y = 0.
fn rounded_cone() -> Brep {
    let (rc, zc, rt, zt) = round_at();
    let at = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(at(0.0, 0.0), at(R_BASE, 0.0)),
        Segment::line(at(R_BASE, 0.0), at(rt, zt)),
        Segment::arc(at(rc, zc), at(rt, zt), at(rc, HEIGHT), Sense::Forward),
        Segment::line(at(rc, HEIGHT), at(0.0, HEIGHT)),
        Segment::line(at(0.0, HEIGHT), at(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    scx_make::revolve(
        &region,
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// Simpson's rule over `[lo, hi]` in 2000 steps.
fn simpson(f: &dyn Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    let n = 2000;
    let h = (hi - lo) / f64::from(n);
    (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(lo + f64::from(i) * h)
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// The rounded frustum less the notch: the frustum up to where the round meets the cone and
/// the round's torus above it, by Pappus in closed form, less the integral over z of the lens
/// the notch's disc (radius `NOTCH`, centre `d` from the axis) shares with the profile's
/// circle there, by Simpson's rule (over z on the cone and the round's angle on the torus).
fn want(d: f64) -> f64 {
    let (rc, zc, rt, zt) = round_at();
    let frustum = PI * zt / 3.0 * (R_BASE * R_BASE + R_BASE * rt + rt * rt);
    // the integral over t = z - zc of pi (rc + sqrt(ROUND² - t²))²
    let torus = |t: f64| {
        let root = (ROUND * ROUND - t * t).max(0.0).sqrt();
        (rc * rc + ROUND * ROUND) * t - t * t * t / 3.0
            + rc * (t * root + ROUND * ROUND * (t / ROUND).asin())
    };
    let rounded = frustum + PI * (torus(ROUND) - torus(zt - zc));
    let r = NOTCH;
    let lens = |big: f64| {
        let a = big * big * ((d * d + big * big - r * r) / (2.0 * d * big)).acos();
        let b = r * r * ((d * d + r * r - big * big) / (2.0 * d * r)).acos();
        let k = (-d + big + r) * (d + big - r) * (d - big + r) * (d + big + r);
        a + b - 0.5 * k.sqrt()
    };
    let cone_at = |z: f64| R_TOP + (R_BASE - R_TOP) * (HEIGHT - z) / HEIGHT;
    let on_cone = simpson(&|z| lens(cone_at(z)), HEIGHT - DEPTH, zt);
    let on_round = simpson(
        &|th| lens(rc + ROUND * th.cos()) * ROUND * th.cos(),
        ((zt - zc) / ROUND).asin(),
        PI / 2.0,
    );
    rounded - on_cone - on_round
}

fn proved(body: &Brep, what: &str, cx: &mut Cx<'_>) {
    match scx_check::contract(body, cx, Contacts::Radial) {
        Ok(_) | Err(ContractError::Mass(_)) => {}
        Err(e) => panic!("{what}: {e:?}"),
    }
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The rounded frustum less the r 0.06 notch from z = 999.5 to the top (and past it), centred
/// on the r 0.5 circle at the angle (0.06 + d) / 0.5 from the seam, for d = 2e-5 (the issue's
/// script), 1e-5, 0 and -1e-5. Each is one valid solid at the closed form.
#[test]
fn a_round_notch_beside_a_rounded_cone_rims_seam_is_cut() {
    let cone = rounded_cone();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    proved(&cone, "the rounded cone", &mut cx);
    for d in [2e-5, 1e-5, 0.0, -1e-5_f64] {
        let (s, c) = ((NOTCH + d) / R_TOP).sin_cos();
        let centre = [R_TOP * c, R_TOP * s];
        let want = want(R_TOP);
        for top in [DEPTH, 2.0 * DEPTH] {
            let notch = cylinder(
                &frame(
                    [centre[0], centre[1], HEIGHT - DEPTH],
                    [0.0, 0.0, 1.0],
                    [1.0, 0.0, 0.0],
                ),
                Length::from_mm(NOTCH),
                Length::from_mm(top),
                &mut cx,
            )
            .unwrap()
            .body;
            let what = format!("d {d:e}, notch {top}");
            let cut = boolean(&cone, &notch, BooleanOp::Subtract, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            proved(&cut, &what, &mut cx);
            assert_eq!(cut.regions().filter(|r| r.is_solid()).count(), 1, "{what}");
            let v = volume(&cut);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{what}: {v} against {want}"
            );
        }
    }
}
