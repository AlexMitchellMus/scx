// Written for solidcorex. Apache-2.0.
//! The width of a thread's groove whose flanks move, enclosed ([`ThreadGroove`], row `PF10713`),
//! against the width worked out point by point from the moved lines.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_6, TAU};

use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Generator, Motion, OverRadii, Procedural, Screw, ScrewLine, Surface, Sweep, ThreadGroove,
    screw_line,
};

/// The M6x1 groove: its floor's radius, half its floor's width.
const FLOOR: f64 = 3.0;
const HALF: f64 = 0.0625;

/// The flank from the groove's floor in to radius 2.3, `up` or down from the middle, `at` along
/// the axis, swept by a turn and a half of a screw of `pitch`.
fn flank(up: f64, at: f64, pitch: f64) -> ScrewLine {
    let half = |r: f64| HALF + (FLOOR - r) * fmath::tan(FRAC_PI_6);
    let screw = Screw::stationed(
        Point3::ORIGIN,
        Vec3::Z.normalized().unwrap(),
        pitch,
        None,
        (0..=15).map(|i| TAU * f64::from(i) / 10.0).collect(),
    )
    .unwrap();
    let from = Point3::new(FLOOR, 0.0, at + up * half(FLOOR));
    let to = Point3::new(2.3, 0.0, at + up * half(2.3));
    let line = Generator::Line {
        origin: from,
        direction: to - from,
    };
    let sweep = Sweep::from_generator(
        &line,
        Extent1d::new(0.0, 1.0).unwrap(),
        Motion::Screw(screw),
    )
    .unwrap();
    screw_line(&Surface::Procedural(std::sync::Arc::new(
        Procedural::new(scx_surface::Definition::Sweep(sweep)).unwrap(),
    )))
    .unwrap()
}

/// Which way along the flank's natural normal is `up` along the axis: the velocity of the screw
/// crossed with the line.
fn grows(line: &ScrewLine, up: f64) -> f64 {
    let [a, b] = line.points;
    let along = Vec3::Z * (line.screw.pitch() / TAU) + Vec3::Z.cross(a - Point3::ORIGIN);
    (along.cross(b - a).z * up).signum()
}

/// Half the groove's height at radius `r`, the flank moved by `w` along its sweep's normal.
fn height(r: f64, w: f64, pitch: f64) -> f64 {
    let (t, k) = (fmath::tan(FRAC_PI_6), pitch / TAU);
    let to = |q: f64| {
        let n = (1.0 + t * t + (k / q) * (k / q)).sqrt();
        let (a, b) = (q + w * t / n, w * k / (q * n));
        let up = HALF + (FLOOR - q) * t + w / n + k * fmath::atan2(b, a);
        (fmath::hypot(a, b), up)
    };
    let (mut lo, mut hi) = (0.5, 8.0);
    for _ in 0..60 {
        let q = 0.5 * (lo + hi);
        if to(q).0 < r { lo = q } else { hi = q }
    }
    to(lo).1
}

/// The groove of a thread, its two flanks given in either order, the upper one `turns` whole turns
/// off along the axis.
fn groove(pitch: f64, turns: f64, upper_first: bool) -> ThreadGroove {
    let (low, high) = (
        flank(-1.0, 10.0, pitch),
        flank(1.0, 10.0 + turns * pitch, pitch),
    );
    let low = (&low, grows(&low, -1.0));
    let high = (&high, grows(&high, 1.0));
    ThreadGroove::new(if upper_first {
        [high, low]
    } else {
        [low, high]
    })
    .unwrap()
}

#[test]
fn the_width_is_the_moved_lines_wherever_the_flanks_stand() {
    let stop = Stop::new();
    for (pitch, turns, upper_first) in [
        (1.0, 0.0, false),
        (1.0, 3.0, true),
        (-1.0, -2.0, false),
        (1.75, 0.0, true),
    ] {
        let g = groove(pitch, turns, upper_first);
        for w in [0.0, 0.2, 0.7, 1.2] {
            for r in [2.4585 + w, 2.7 + w, FLOOR + w] {
                let moves = if upper_first {
                    [0.3 * w, w]
                } else {
                    [w, 0.3 * w]
                };
                let got = g.width(moves, Ivl::from(r), &stop).unwrap().unwrap();
                let want = height(r, w, pitch.abs()) + height(r, 0.3 * w, pitch.abs());
                assert!(
                    got.lo - 1e-9 < want && want < got.hi + 1e-9 && got.hi - got.lo < 1e-8,
                    "pitch {pitch}, wall {w}, radius {r}: {got:?} for {want}"
                );
            }
        }
    }
}

/// Grown by the same wall on all sides an M6x1 groove meets its next turn from 0.2157 on.
#[test]
fn the_turns_of_an_m6_groove_meet_from_the_wall_worked_out_by_hand() {
    let stop = Stop::new();
    let g = groove(1.0, 0.0, false);
    let meets = {
        let (mut lo, mut hi) = (0.1, 0.4);
        for _ in 0..60 {
            let w = 0.5 * (lo + hi);
            if 2.0 * height(2.4585 + w, w, 1.0) < 1.0 {
                lo = w;
            } else {
                hi = w;
            }
        }
        lo
    };
    assert!((meets - 0.2157).abs() < 1e-4, "{meets}");
    let apart = |w: f64| {
        g.turns_apart([w, w], [2.4585 + w, FLOOR + w], &stop)
            .unwrap()
    };
    assert_eq!(apart(meets - 1e-6), OverRadii::Everywhere);
    assert_eq!(apart(meets + 1e-6), OverRadii::Fails);
    assert_eq!(apart(1.2), OverRadii::Fails);
    // the two flanks moved in past each other leave no groove at the floor
    let open = |by: f64| g.open([by, by], [2.4585, FLOOR], &stop).unwrap();
    assert_eq!(open(-0.05), OverRadii::Everywhere);
    assert_eq!(open(-0.06), OverRadii::Fails);
}

#[test]
fn two_flanks_of_other_screws_or_of_one_side_are_no_groove() {
    let (low, high, other) = (
        flank(-1.0, 10.0, 1.0),
        flank(1.0, 10.0, 1.0),
        flank(1.0, 10.0, 1.001),
    );
    let (down, up) = (grows(&low, -1.0), grows(&high, 1.0));
    assert!(ThreadGroove::new([(&low, down), (&high, up)]).is_some());
    assert!(ThreadGroove::new([(&low, down), (&other, up)]).is_none());
    assert!(ThreadGroove::new([(&low, down), (&high, -up)]).is_none());
}
