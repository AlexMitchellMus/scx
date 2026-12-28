// Written for solidcorex. Apache-2.0.
//! A cap raised until the round beside it just touches the ball cut into the block (row PF11185).
//! At that one height the round lies inside the ball but for one point, where the block touches
//! itself: a true pinch, kept as asked and said, whichever of the calls moves the cap.
//!
//! The ball of 8 is about the origin, the round of 1 has its axis at `y = 6.6`. It touches the ball
//! from inside where the axis stands `8 - 1` from the origin, at the height `sqrt(7^2 - 6.6^2)`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use crate::sc_b12::{block, cut, face_at, fillet, mm, plane, sphere, vol, with_cx};
use core::f64::consts::FRAC_PI_2;
use scx_brep::Brep;
use scx_brep::op::{Done, Mm, WarningKind};
use scx_check::{Finding, Scope};
use scx_local::Motion;
use scx_num::fmath::{asin, cos, hypot, sin};
use scx_num::vector3d::Vec3;
use scx_offset::direct;

/// The ball.
const R: f64 = 8.;
/// The round.
const RHO: f64 = 1.;
/// The wall.
const WALL: f64 = 7.6;
/// The cap's height before.
const LOW: f64 = 1.1;

/// The volume between the heights 0 and `top` of the block with its cap there: its level sections
/// less the ball's circle inside the wall, summed over the height.
fn upper(top: f64) -> f64 {
    let section = |z: f64, inset: f64| {
        let q = (R * R - z * z).sqrt();
        let y = (WALL - inset).min(q);
        let ball = y * (q * q - y * y).max(0.).sqrt() + q * q * (asin(y / q) + FRAC_PI_2);
        36. * (18. + WALL - inset) - ball
    };
    let sum = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        let h = (b - a) / 4000.;
        (0..4000)
            .map(|i| a + f64::from(i) * h)
            .map(|t| (f(t) + 4. * f(t + h / 2.) + f(t + h)) * h / 6.)
            .sum::<f64>()
    };
    let round = |t: f64| section(top - RHO + RHO * sin(t), RHO * (1. - cos(t))) * RHO * cos(t);
    sum(0., top - RHO, &|z| section(z, 0.)) + sum(0., FRAC_PI_2, &round)
}

/// `done` is the block `of` with its cap at `top`: the volume, the one touch and its warning.
fn touches_once<K>(case: &str, of: &Brep, done: &Done<K>, top: f64) {
    let want = vol(of) + upper(top) - upper(LOW);
    let got = vol(&done.body);
    assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
    let check = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full)).unwrap();
    assert!(
        matches!(
            check.list[..],
            [Finding::VertexNotManifold { pieces: 2, .. }]
        ) && check.undecided.is_empty(),
        "{case}: {check:?}"
    );
    let at = |w: &scx_brep::op::Warning| match w.kind {
        WarningKind::Pinched { at } => Some(at.map(Mm::mm)),
        _ => None,
    };
    let said: Vec<_> = done.report.warnings.iter().filter_map(at).collect();
    let [[x, y, z]] = said[..] else {
        panic!("{case}: {:?}", done.report.warnings)
    };
    let (ty, tz) = ((WALL - RHO) * R / (R - RHO), (top - RHO) * R / (R - RHO));
    let off = hypot(x, hypot(y - ty, z - tz));
    assert!(off < 1e-5, "{case}: {:?} {ty} {tz}", [x, y, z]);
}

#[test]
fn a_cap_raised_to_its_rounds_touch_says_the_touch_from_every_direct_edit() {
    let stock = block([-18., -18., -20.], [36., 18. + WALL, 20. + LOW]);
    let b = cut(
        &fillet(&stock, &[[0., WALL, LOW]], RHO),
        &sphere([0.; 3], R),
    );
    let cap = face_at(&b, [14., 0., LOW]);
    let (long, short) = (R - RHO, WALL - RHO);
    let top = (long * long - short * short).sqrt() + RHO;
    let by = top - LOW;
    let to = plane([0., 0., top], [0., 0., 1.]);
    let up = Motion::Translate(Vec3::Z * by);
    let moved = with_cx(|cx| direct::move_faces(&b, &[cap], up, cx)).unwrap();
    touches_once("moved", &b, &moved, top);
    let laid = with_cx(|cx| direct::replace_faces(&b, &[(cap, to)], cx)).unwrap();
    touches_once("replaced", &b, &laid, top);
    let pulled = with_cx(|cx| {
        let drag = direct::prepare(&b, &[cap], cx).unwrap();
        drag.apply(Motion::Offset(mm(by)), cx).unwrap()
    });
    touches_once("dragged", &b, &pulled, top);
}
