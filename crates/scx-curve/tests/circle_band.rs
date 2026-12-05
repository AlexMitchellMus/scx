// Written for solidcorex. Apache-2.0.
//! The pin's #18065 circle band tests (its `curve_class::p3` tests of `curve_runs_along`
//! over the half-torus seam's circles), on [`Curve::proved_along`], the paired path
//! `scx_boolean::faceface::runs_along` takes for two circles whose closed form
//! (`circles_run_along`) does not hold: a boss's top circle of radius `0.07` about
//! `(cx, 0, 0)` and a closed circular edge of radius `2.4` about the origin, both in
//! `z = 0`. The boss's arc about its apex overhangs the edge by `cx + 0.07 - 2.4`.
//!
//! scx takes no rounding allowance past the band (docs/88, "No √3-ulp allowance"): the pin
//! proves the arc whose gap is over the band by its stored radius's rounding (`4.2e-16`,
//! under the pin's `coordinate_resolution`, `7.7e-16`); scx proves it only at a reach that
//! holds the true gap, and the arc owes `Owed::RunAlongSampled` in a Boolean.

#![allow(clippy::unwrap_used)]

use std::f64::consts::TAU;

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion as X;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

const TOL: f64 = 2.0e-5;
const CX: f64 = 2.33002;
const RA: f64 = 0.070_000_000_000_000_13;
const RE: f64 = 2.4;
/// The half-width of the apex piece in the boss's angle, as the pin's `apex_piece`.
const HALF: f64 = 0.0016;

fn circle(centre: Point3, x: Vec3, y: Vec3, r: f64) -> Curve {
    let frame = Frame::new(centre, x.cross(y), x).unwrap();
    Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
}

/// The boss's top circle about `(cx, 0, 0)` of radius `r`.
fn boss(cx: f64, r: f64) -> Curve {
    circle(
        Point3::new(cx, 0.0, 0.0),
        Vec3::new(0.817_868_193_157_977_4, 0.575_405_612_260_173_8, 0.0),
        Vec3::new(-0.575_405_612_260_173_8, 0.817_868_193_157_977_4, 0.0),
        r,
    )
}

/// The closed circular edge, its seam at `(-2.4, 0, 0)`, far from the apex.
fn edge() -> Curve {
    circle(
        Point3::ORIGIN,
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        RE,
    )
}

/// The edge's parameter of the foot of `p` (closed form: its angle in the edge's frame).
fn foot(p: Point3) -> f64 {
    fmath::atan2(-p.y, -p.x).rem_euclid(TAU)
}

/// The boss's angle at its apex, its point farthest from the edge's centre (along `+x`).
fn apex() -> f64 {
    fmath::atan2(-0.575_405_612_260_173_8, 0.817_868_193_157_977_4)
}

/// Whether the piece `[t0, t1]` of `c` runs within `reach` of the edge's stretch between the
/// feet of its ends, as `runs_along` asks it.
fn along(c: &Curve, [t0, t1]: [f64; 2], reach: f64) -> bool {
    let e = edge();
    let (s0, s1) = (foot(c.point(t0)), foot(c.point(t1)));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    c.proved_along(&e, [t0, s0], [t1, s1], reach, &mut budget, &stop)
        .unwrap()
}

fn apex_piece() -> [f64; 2] {
    [apex() - HALF, apex() + HALF]
}

/// The pin's `an_arc_overhanging_a_circular_edge_by_the_band_runs_along_it_in_closed_form`.
/// The closed-form gap `cx + ra - re` is over the band by the stored radius's rounding, within
/// the pin's resolution allowance, which proves it. scx proves nothing past the band, so the
/// arc is not along at the band itself (an on-purpose difference); a reach a hair past the
/// true gap proves it, so the certificate is not what refuses.
#[test]
fn an_arc_overhanging_a_circular_edge_by_the_band_is_proved_only_past_its_true_gap() {
    let excess = X::of(CX).add(&X::of(RA)).sub(&X::of(RE)).sub(&X::of(TOL));
    assert_eq!(excess.sign(), 1, "the closed-form gap is above the band");
    assert_eq!(
        excess.sub(&X::of(7.69e-16)).sign(),
        -1,
        "within the pin's resolution allowance"
    );
    let c = boss(CX, RA);
    assert!(!along(&c, apex_piece(), TOL));
    assert!(along(&c, apex_piece(), TOL * (1.0 + 1e-9)));
}

/// The pin's `an_arc_overhanging_a_circular_edge_past_the_resolution_does_not_run_along_it`:
/// the boss's centre a few units further out puts its gap past the band, and the arc is not
/// along it.
#[test]
fn an_arc_overhanging_a_circular_edge_past_the_band_does_not_run_along_it() {
    for cx in [CX + 1.0e-15, CX + 2.0e-15, CX + 1.0e-12, CX + 1.0e-7] {
        assert!(!along(&boss(cx, RA), apex_piece(), TOL), "centre {cx}");
    }
}

/// The pin's `an_arc_whose_nurb_bulges_past_the_band_does_not_run_along_it`: what is proved
/// is the curve as stored. A boss whose circle lies `1e-9` within the band runs along the
/// edge; the NURBS form of a circle `2e-9` larger, bulging `1e-9` past the band, does not.
/// (scx's circles are analytic and carry no stored NURB, so the bulging curve is the NURBS
/// form itself.)
#[test]
fn an_arc_whose_nurbs_bulges_past_the_band_does_not_run_along_it() {
    let cx = CX - 1.0e-9;
    assert!(along(&boss(cx, RA), apex_piece(), TOL));
    let [a, b] = apex_piece();
    let larger = boss(cx, RA + 2.0e-9)
        .nurbs_form(Extent1d::new(a, b).unwrap())
        .unwrap();
    let d = larger.curve.domain();
    let bulge = Curve::Nurbs(larger.curve);
    let (t0, t1) = (d.min(), d.max());
    let mid = bulge.point(0.5 * (t0 + t1));
    assert!(mid.to_vec().length() - RE > TOL, "{mid:?}");
    assert!(!along(&bulge, [t0, t1], TOL));
}
