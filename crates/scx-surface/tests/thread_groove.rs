// Written for solidcorex. Apache-2.0.
//! The width of a thread's groove whose flanks move, enclosed ([`ThreadGroove`], row `PF10713`),
//! against the width worked out point by point from the moved lines.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_6, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::one_to_one::Halted;
use scx_surface::{
    FlankLine, Generator, Motion, OverRadii, Procedural, RadialLaw, Screw, Surface, Sweep,
    ThreadGroove, as_screw_within, net_screw, net_screw_within,
};

/// The M6x1 groove: its floor's radius, half its floor's width.
const FLOOR: f64 = 3.0;
const HALF: f64 = 0.0625;

/// The flank from the groove's floor in to radius 2.3, `up` or down from the middle, `at` along
/// the axis, swept by a turn and a half of a screw of `pitch`.
fn flank(up: f64, at: f64, pitch: f64) -> FlankLine {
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
    FlankLine::of(&Surface::Procedural(std::sync::Arc::new(
        Procedural::new(scx_surface::Definition::Sweep(sweep)).unwrap(),
    )))
    .unwrap()
}

/// Which way along the flank's natural normal is `up` along the axis: the velocity of the screw
/// crossed with the line.
fn grows(line: &FlankLine, up: f64) -> f64 {
    let [a, b] = line.points;
    let along = Vec3::Z * (line.pitch / TAU) + Vec3::Z.cross(a - Point3::ORIGIN);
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
                let got = g
                    .width(moves, Ivl::from(r), &mut Budget::unlimited(), &stop)
                    .unwrap()
                    .unwrap();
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
        g.turns_apart(
            [w, w],
            [2.4585 + w, FLOOR + w],
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
    };
    assert_eq!(apart(meets - 1e-6), OverRadii::Everywhere);
    assert_eq!(apart(meets + 1e-6), OverRadii::Fails);
    assert_eq!(apart(1.2), OverRadii::Fails);
    // the two flanks moved in past each other leave no groove at the floor
    let open = |by: f64| {
        g.open([by, by], [2.4585, FLOOR], &mut Budget::unlimited(), &stop)
            .unwrap()
    };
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

/// A square flank at height `at` from radius 3 in to 2.3, by `turns` turns of a screw of `pitch`
/// about the z axis; and the way it grows.
fn square(at: f64, pitch: f64, turns: i32, up: f64) -> (FlankLine, f64) {
    let screw = Screw::stationed(
        Point3::ORIGIN,
        Vec3::Z.normalized().unwrap(),
        pitch,
        None,
        (0..=10 * turns)
            .map(|i| TAU * f64::from(i) / 10.0)
            .collect(),
    )
    .unwrap();
    let line = Generator::Line {
        origin: Point3::new(3.0, 0.0, at),
        direction: Vec3::new(-0.7, 0.0, 0.0),
    };
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::from_generator(&line, range, Motion::Screw(screw)).unwrap();
    let made = Procedural::new(scx_surface::Definition::Sweep(sweep)).unwrap();
    let line = FlankLine::of(&Surface::Procedural(std::sync::Arc::new(made))).unwrap();
    let grows = grows(&line, up);
    (line, grows)
}

/// Whether the turns between two square flanks are proved apart, in both orders; `None` for no
/// groove.
fn both_orders(low: &(FlankLine, f64), high: &(FlankLine, f64), by: f64) -> [Option<OverRadii>; 2] {
    let (low, high) = ((&low.0, low.1), (&high.0, high.1));
    [[low, high], [high, low]].map(|flanks| {
        let g = ThreadGroove::new(flanks)?;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        Some(
            g.turns_apart([by, by], [2.4, 2.9], &mut budget, &stop)
                .unwrap(),
        )
    })
}

/// A second screw whose pitch is a little greater runs into the next turn of the first after some
/// turns, though at the first turn they stand apart (t2 1357I): far along the axis, where the
/// places' own size had let that pass for one screw.
#[test]
fn a_second_screw_that_gains_on_the_first_is_not_called_apart() {
    let low = square(1.0e6, 1.0, 3, -1.0);
    let gaining = square(1.0e6 + 0.999_75, 1.0001, 3, 1.0);
    for got in both_orders(&low, &gaining, 0.000_09) {
        assert_ne!(got, Some(OverRadii::Everywhere));
    }
    // the same with one screw is apart: 0.99975 and 0.00018 of 1
    let one = square(1.0e6 + 0.999_75, 1.0, 3, 1.0);
    for got in both_orders(&low, &one, 0.000_09) {
        assert_eq!(got, Some(OverRadii::Everywhere));
    }
}

/// So near that the two are tried as one screw: what the pitches differ by adds up over the turns,
/// 1e-9 a turn, and the room left is 1e-7.
#[test]
fn what_two_readings_of_a_screw_differ_by_adds_up_over_the_turns() {
    for (turns, apart) in [(3, true), (400, false)] {
        let low = square(0.0, 1.0, turns, -1.0);
        let high = square(1.0 - 1.0e-7, 1.0 + 1.0e-9, turns, 1.0);
        for got in both_orders(&low, &high, 0.0) {
            let got = got.unwrap();
            assert_eq!(
                got == OverRadii::Everywhere,
                apart,
                "{turns} turns: {got:?}"
            );
        }
    }
}

#[test]
fn a_question_ends_with_its_budget_and_its_stop() {
    let g = groove(1.0, 0.0, false);
    let ask = |budget: &mut Budget, stop: &Stop| g.turns_apart([0.2; 2], [2.66, 3.2], budget, stop);
    let mut whole = Budget::unlimited();
    assert_eq!(
        ask(&mut whole, &Stop::new()).unwrap(),
        OverRadii::Everywhere
    );
    assert!(whole.used() > 4);
    let short = ask(&mut Budget::new(whole.used() - 1), &Stop::new());
    assert!(matches!(short, Err(Halted::Exhausted(_))), "{short:?}");
    let stop = Stop::new();
    stop.set();
    let stopped = ask(&mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(Halted::Stopped)), "{stopped:?}");
}

/// Two square flanks of the pitches `p` and `q`, the upper one starting `p - gap` over the lower,
/// by `turns` turns from the angle `start` on: whether their turns are proved apart, both orders.
fn two_pitches(start: f64, turns: i32, gap: f64) -> [Option<OverRadii>; 2] {
    let (p, q) = (
        0.8_f64.next_up().next_up(),
        0.8_f64.next_up().next_up().next_up(),
    );
    let turn = Extent1d::new(start, start + TAU * f64::from(turns)).unwrap();
    let line = |z: f64, pitch: f64| FlankLine {
        points: [Point3::new(3.0, 0.0, z), Point3::new(2.3, 0.0, z)],
        origin: Point3::ORIGIN,
        axis: Vec3::Z.normalized().unwrap(),
        pitch,
        turn,
    };
    both_orders(&(line(0.0, p), -1.0), &(line(p - gap, q), 1.0), 0.0)
}

/// Pitches a last bit apart give one rise a radian once divided, and the upper flank still runs
/// past the next lower turn after 1500 turns, or one turn after a start far round (t2 1360P).
#[test]
fn pitches_a_last_bit_apart_add_up_over_the_angle() {
    assert_eq!(0.8_f64.next_up().next_up(), 0.800_000_000_000_000_3);
    for (start, turns, gap) in [(0.0, 2000, 1.0e-13), (1.0e10, 3, 1.0e-7)] {
        for got in two_pitches(start, turns, gap) {
            assert!(got.is_some());
            assert_ne!(got, Some(OverRadii::Everywhere), "{start} {turns}");
        }
    }
    // room for all that the pitches differ by: apart
    for (start, turns, gap) in [(0.0, 2000, 1.0e-9), (1.0e10, 3, 1.0e-5)] {
        for got in two_pitches(start, turns, gap) {
            assert_eq!(got, Some(OverRadii::Everywhere), "{start} {turns}");
        }
    }
}

/// A search is paid for cell by cell and step by step: one unit short of any part of it, nothing
/// past the grant is read.
#[test]
fn a_flank_s_search_is_paid_for_as_it_goes() {
    let g = groove(1.0, 0.0, false);
    let ask = |budget: &mut Budget| g.width([0.2; 2], Ivl::from(2.9), budget, &Stop::new());
    let mut whole = Budget::unlimited();
    let width = ask(&mut whole).unwrap();
    assert!(width.is_some() && whole.used() > 4);
    assert_eq!(ask(&mut Budget::new(whole.used())).unwrap(), width);
    for grant in 0..whole.used() {
        let mut budget = Budget::new(grant);
        let got = ask(&mut budget);
        assert!(matches!(got, Err(Halted::Exhausted(_))), "{grant}: {got:?}");
        assert_eq!(budget.used(), grant + 1);
    }
}

/// Only a net with a screw's knots is paid for by its points; any other is turned away at a look
/// or on the way through its knots.
#[test]
fn a_net_that_is_no_screw_s_costs_no_reading() {
    let screw = Screw::stationed(
        Point3::ORIGIN,
        Vec3::Z.normalized().unwrap(),
        1.0,
        None,
        (0..=15).map(|i| TAU * f64::from(i) / 10.0).collect(),
    )
    .unwrap();
    let line = Generator::Line {
        origin: Point3::new(3.0, 0.0, 0.0),
        direction: Vec3::new(-0.7, 0.0, 0.0),
    };
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::from_generator(&line, range, Motion::Screw(screw)).unwrap();
    let made = Procedural::new(scx_surface::Definition::Sweep(sweep)).unwrap();
    let net = made.net();
    // 16 stations, 15 rows between them, two points each
    let ask = |net, limit| {
        let mut budget = Budget::new(limit);
        let found = net_screw_within(net, &mut budget, &Stop::new());
        (found.map(|x| x.is_some()), budget.used())
    };
    // its 28 knots between the ends are one block
    assert_eq!(ask(net, 63), (Ok(true), 63));
    assert!(matches!(ask(net, 62), (Err(Halted::Exhausted(_)), 63)));
    assert!(matches!(ask(net, 0), (Err(Halted::Exhausted(_)), 1)));
    assert!(net_screw(net).is_some());
    let other = net.swapped();
    assert_eq!(ask(&other, 0), (Ok(false), 0));
    assert!(net_screw(&other).is_none());
}

/// A procedural wall is read for one unit however long its law or its turn: a law of 100,000 angles
/// past the turn, nought but for the last, and a line swept over 2000 turns (t2 1362U).
#[test]
fn a_long_law_and_a_long_turn_cost_a_look() {
    let wall = |law: Option<RadialLaw>, turns: i32| {
        let stations = (0..=10 * turns).map(|i| TAU * f64::from(i) / 10.0);
        let axis = Vec3::Z.normalized().unwrap();
        let screw = Screw::stationed(Point3::ORIGIN, axis, 1.0, law, stations.collect()).unwrap();
        let line = Generator::Line {
            origin: Point3::new(3.0, 0.0, 0.0),
            direction: Vec3::new(-0.7, 0.0, 0.0),
        };
        let range = Extent1d::new(0.0, 1.0).unwrap();
        let sweep = Sweep::from_generator(&line, range, Motion::Screw(screw)).unwrap();
        let made = Procedural::new(scx_surface::Definition::Sweep(sweep)).unwrap();
        Surface::Procedural(std::sync::Arc::new(made))
    };
    let law = |last: f64| {
        let angles = (0..100_000).map(|i| 100.0 + f64::from(i)).collect();
        let mut offsets = vec![0.0; 99_999];
        offsets.push(last);
        RadialLaw::new(Vec3::X, angles, offsets).unwrap()
    };
    assert!(law(0.0).is_nought() && !law(0.1).is_nought());
    for (wall, found) in [
        (wall(Some(law(0.1)), 1), false),
        (wall(Some(law(0.0)), 1), true),
        (wall(None, 2000), true),
    ] {
        let ask = |limit, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = as_screw_within(&wall, &mut budget, stop);
            (got.map(|x| x.is_some()), budget.used())
        };
        let clear = Stop::new();
        assert_eq!(ask(1, &clear), (Ok(found), 1));
        assert!(matches!(ask(0, &clear), (Err(Halted::Exhausted(_)), 1)));
        let set = Stop::new();
        set.set();
        assert_eq!(ask(1, &set), (Err(Halted::Stopped), 0));
        assert_eq!(FlankLine::of(&wall).is_some(), found);
    }
    let long = FlankLine::of(&wall(None, 2000)).unwrap();
    assert_eq!((long.pitch, long.turn.max()), (1.0, TAU * 20_000.0 / 10.0));
}
