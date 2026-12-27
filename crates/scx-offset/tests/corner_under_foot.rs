// Written for solidcorex. Apache-2.0.
//! Row `PF10346` (solidcore's #41009): a plate's side moved in beside a boss whose foot round runs
//! over that side's rounded corner. The corner cannot be taken off from under the foot, and must
//! then not be left where it was for the moved side to cut, as a lug's tip is.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::PI;

use scx_brep::Brep;
use scx_local::{DeleteRefusal, LocalError, LocalRefusal};
use scx_offset::OffsetError;

use crate::sc_b12::{
    block, cylinder, edges_at, face_at, fillet, offset_at, rel, sound, union, vol,
};

/// A 40 x 50 x 8 plate about the origin, its corners rounded 9, with a boss `R` = 7 wide and 6 high
/// at `at`, its foot rounded `foot`.
fn plate(at: [f64; 2], foot: f64) -> Brep {
    let mut b = block([-20.0, -25.0, 0.0], [40.0, 50.0, 8.0]);
    for [x, y] in [[20.0, 25.0], [20.0, -25.0], [-20.0, 25.0], [-20.0, -25.0]] {
        b = fillet(&b, &[[x, y, 4.0]], 9.0);
    }
    let boss = cylinder([at[0], at[1], 7.0], [0.0, 0.0, 1.0], 7.0, 7.0);
    fillet(&union(&b, &boss), &[[at[0] - 7.0, at[1], 8.0]], foot)
}

/// The volume of [`plate`] with its +x side at `x`: the plate, the boss, and the foot round summed
/// over the angle about the boss, along each ray up to the plate's outline.
fn volume(at: [f64; 2], foot: f64, x: f64) -> f64 {
    let on = |p: [f64; 2]| {
        let (dx, dy) = (p[0] - (x - 9.0), p[1] - 16.0);
        p[0] < x && p[1] < 25.0 && !(dx > 0.0 && dy > 0.0 && dx * dx + dy * dy > 81.0)
    };
    // the integral of (height * radius) from the foot's own edge in to `q` short of it
    let sum = |q: f64| {
        let s = (foot * foot - q * q).max(0.0).sqrt();
        let i0 = (q * s + foot * foot * scx_num::fmath::asin(q / foot)) / 2.0;
        (7.0 + foot) * (foot * q - i0) - (foot * q * q / 2.0 + s * s * s / 3.0)
    };
    let n = 20_000;
    let step = 2.0 * PI / f64::from(n);
    let mut v = ((x + 20.0) * 50.0 - (4.0 - PI) * 81.0) * 8.0 + PI * 49.0 * 6.0;
    for i in 0..n {
        let a = (f64::from(i) + 0.5) * step;
        let ray = [scx_num::fmath::cos(a), scx_num::fmath::sin(a)];
        let (mut lo, mut hi) = (7.0, 7.0 + foot);
        for _ in 0..45 {
            let mid = f64::midpoint(lo, hi);
            if on([at[0] + mid * ray[0], at[1] + mid * ray[1]]) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        v += (sum(foot) - sum(foot - (lo - 7.0))) * step;
    }
    v
}

/// The corner, left behind, made the part 12.6 too large at -0.2 with nothing said. The move is
/// refused, naming the corner's round.
#[test]
fn a_corner_that_cannot_come_off_from_under_a_foot_is_not_left_behind() {
    let at = [12.1, 17.5];
    let part = plate(at, 0.6);
    assert!(rel(vol(&part), volume(at, 0.6, 20.0)) < 2e-8);
    let edge = edges_at(&part, &[[20.0, 16.0, 4.0]])[0];
    let side = face_at(&part, [20.0, 0.0, 4.0]);
    let corner = part
        .edge(edge)
        .unwrap()
        .fins()
        .map(|n| n.face)
        .find(|f| *f != side);
    for d in [-0.05, -0.2] {
        match offset_at(&part, &[([20.0, 0.0, 4.0], d)]) {
            Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
                DeleteRefusal::GapDoesNotClose { faces, .. },
            )))) => assert_eq!(faces, corner.into_iter().collect::<Vec<_>>(), "{d}"),
            other => panic!("{d}: {:?}", other.map(|b| vol(&b))),
        }
    }
}

/// Where the corner does come off under the foot, it follows the side as before.
#[test]
fn a_corner_that_comes_off_under_a_foot_follows_its_side() {
    let at = [12.0, 15.2];
    let part = plate(at, 2.0);
    for d in [-0.9, -0.2, 0.5] {
        let made = offset_at(&part, &[([20.0, 0.0, 4.0], d)]).unwrap();
        sound("moved", &made);
        let want = volume(at, 2.0, 20.0 + d);
        assert!(
            rel(vol(&made), want) < 2e-8,
            "{d}: {} against {want}",
            vol(&made)
        );
    }
}
