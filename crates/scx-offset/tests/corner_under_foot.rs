// Written for solidcorex. Apache-2.0.
//! Row `PF10346` (solidcore's #41009): a plate's side moved in beside a boss whose foot round runs
//! over that side's rounded corner. The corner cannot be taken off from under the foot, and must
//! then not be left where it was for the moved side to cut, as a lug's tip is. Nor may the foot be
//! left hanging over the corner's new place (row `PF10364`).
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, Motion};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, direct, offset_faces};

use crate::sc_b12::{
    block, cylinder, edge_at, edges_at, extrude_xy, face_at, fillet, mm, offset_at, polygon, rel,
    sound, union, vol, with_cx,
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
    assert!(rel(vol(&part), volume(at, 0.6, 20.0)) < 1e-10);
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

/// The round on the upright edge between the plate's +x side and the side beyond it.
fn corner_of(part: &Brep, y: f64) -> (FaceId, FaceId) {
    let side = face_at(part, [20.0, 0.0, 4.0]);
    let edge = edge_at(part, [20.0, y, 4.0]);
    let mut round = part.edge(edge).unwrap().fins().map(|n| n.face);
    (side, round.find(|f| *f != side).unwrap())
}

/// A plate whose +x side meets a side leaning 20 degrees in a corner of 70, rounded 8: narrower than
/// a right angle as a lug's tip is, but with the foot of a boss over it. It was left behind (31
/// too large). On an ordinary budget the corner's own refusal is the answer; on every shorter one
/// another error, and never a part.
#[test]
fn a_narrow_corner_under_a_foot_is_not_left_behind_on_any_budget() {
    let lean = 20_f64.to_radians();
    let (sin, cos) = (scx_num::fmath::sin(lean), scx_num::fmath::cos(lean));
    let far = 25.0 - 40.0 * sin / cos;
    let outline = [[20.0, -25.0], [20.0, 25.0], [-20.0, far], [-20.0, -25.0]];
    let mut plate = extrude_xy(polygon(&outline), 0.0, 8.0);
    for ([x, y], r) in outline.into_iter().zip([4.0, 8.0, 4.0, 4.0]) {
        plate = fillet(&plate, &[[x, y, 4.0]], r);
    }
    // the corner round's centre, and the boss 2.8 from it, 100 degrees round from the side
    let y = 25.0 - 8.0 * (1.0 + sin) / cos;
    let turn = 100_f64.to_radians();
    let at = [
        12.0 + 2.8 * scx_num::fmath::cos(turn),
        y + 2.8 * scx_num::fmath::sin(turn),
    ];
    let boss = cylinder([at[0], at[1], 7.0], [0.0, 0.0, 1.0], 5.0, 6.0);
    let part = fillet(&union(&plate, &boss), &[[at[0] - 5.0, at[1], 8.0]], 0.3);
    let (side, corner) = corner_of(&part, y);
    let (doc, stop) = (Document::default(), Stop::new());
    // the kind of any other error, `None` for the corner's own refusal
    let other = |limit: Option<u64>| {
        let settings = limit.map_or_else(Settings::new, |n| Settings::new().with_budget(n));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match offset_faces(&part, &[(side, mm(-0.4))], Join::Extend, &mut cx) {
            Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Delete(
                DeleteRefusal::GapDoesNotClose { faces, .. },
            )))) => {
                assert_eq!(faces, vec![corner], "{limit:?}");
                None
            }
            Err(e) => Some(e.kind()),
            Ok(done) => panic!("{limit:?}: a part of {}", vol(&done.body)),
        }
    };
    assert_eq!(other(None), None);
    let (mut limit, mut spent) = (1, 0);
    while let Some(kind) = other(Some(limit)) {
        spent += u32::from(kind == ErrorKind::Exhausted);
        limit += limit / 4 + 1;
    }
    assert!(spent > 0);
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
            rel(vol(&made), want) < 1e-10,
            "{d}: {} against {want}",
            vol(&made)
        );
    }
}

/// Row `PF10364`: here the corner comes off and goes back, and its new round took the plate away from
/// under the foot, which stayed whole and hung over it, 0.033 too much. Refused, by the face offset
/// and the direct move alike, naming the foot. Out by 2 the corner has left the foot, which runs over the
/// plate's other side alone.
#[test]
fn a_foot_is_not_left_hanging_over_the_corner_that_follows_a_side() {
    let at = [11.5, 16.9];
    let part = plate(at, 1.2);
    assert!(rel(vol(&part), volume(at, 1.2, 20.0)) < 1e-10);
    let side = [20.0, 0.0, 4.0];
    let foot = face_at(
        &part,
        [
            at[0] - 7.0 - 1.2 * (1.0 - FRAC_1_SQRT_2),
            at[1],
            8.0 + 1.2 * (1.0 - FRAC_1_SQRT_2),
        ],
    );
    let direct = |d: f64| {
        let by = Motion::Offset(Length::from_mm(d));
        with_cx(|cx| direct::move_faces(&part, &[face_at(&part, side)], by, cx)).map(|m| m.body)
    };
    for d in [-0.05, -0.2] {
        for made in [offset_at(&part, &[(side, d)]), direct(d)] {
            match made {
                Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                    face,
                    why: BlendWhy::Hanging,
                })) => assert_eq!(face, foot, "{d}"),
                other => panic!("{d}: {:?}", other.map(|b| vol(&b))),
            }
        }
    }
    for made in [offset_at(&part, &[(side, 2.0)]), direct(2.0)] {
        let made = made.unwrap();
        sound("out", &made);
        assert!(
            rel(vol(&made), volume(at, 1.2, 22.0)) < 1e-10,
            "{}",
            vol(&made)
        );
    }
}
