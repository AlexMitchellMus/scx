// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::panic)]

use super::*;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{PlainCx, Settings};
use scx_num::budget::Stop;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

/// A prism over a regular polygon and all its faces but the lower end: no side is square to the
/// next, and each is square to the upper end, picked last.
fn prism(n: u32) -> (Brep, Vec<(FaceId, Length)>) {
    let doc = Document::default();
    let corner = |i: u32| {
        let (s, c) =
            scx_num::fmath::sin_cos(core::f64::consts::TAU * f64::from(i % n) / f64::from(n));
        Point2::new(50. * c, 50. * s)
    };
    let sides = (0..n).map(|i| Segment::line(corner(i), corner(i + 1)));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(10.));
    let mut plain = PlainCx::new();
    let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc));
    let b = made.unwrap().body.clone();
    let high = |f: &Face<'_>| f.uses().all(|u| u.start().point().z > 9.);
    let side = |f: &Face<'_>| {
        f.uses()
            .any(|u| (u.start().point().z - u.end().point().z).abs() > 9.)
    };
    let mut picks: Vec<_> = b.faces().filter(side).collect();
    picks.extend(b.faces().filter(high));
    let asks = picks
        .iter()
        .map(|f| (f.id(), Length::from_mm(-1.)))
        .collect();
    (b, asks)
}

/// What [`flush`] reads of the picks before it follows any: how many slanted picks meet an end.
fn read_picks(b: &Brep, asks: &[(FaceId, Length)], tick: &mut Tick<'_>) -> Option<usize> {
    let mut beside = Beside::default();
    let levels = levels_of(b, asks, &mut beside, tick)?;
    let of = |low: bool| {
        let picked = asks.iter().zip(&levels);
        picked
            .filter(move |(_, l)| l.is_some() == low)
            .map(|(a, _)| *a)
    };
    let met = meetings(
        b,
        &of(false).collect(),
        &of(true).collect(),
        &mut beside,
        tick,
    )?;
    Some(met.values().map(Vec::len).sum())
}

/// Slanted picks are read off the faces beside them, never pair by pair: each side more costs what
/// the first did, with the one end they all meet last among the picks and without it. A grant may
/// run out and a stop may come at any unit.
#[test]
fn many_slanted_picks_are_read_at_one_cost_each() {
    let count = |n: u32, end: bool| {
        let (b, mut asks) = prism(n);
        if !end {
            asks.pop();
        }
        let mut asked = 0_u32;
        let met = read_picks(&b, &asks, &mut || {
            asked += 1;
            Some(())
        });
        assert_eq!(met, Some(if end { asks.len() - 1 } else { 0 }));
        asked
    };
    for end in [true, false] {
        let [a, b, c] = [16, 32, 64].map(|n| count(n, end));
        assert!(c - b <= 2 * (b - a) + 8, "{a} {b} {c}, with the end {end}");
    }
    let (b, asks) = prism(8);
    let all = count(8, true);
    for last in 0..all {
        let (mut plain, mut budget) = (PlainCx::new(), Budget::new(last.into()));
        let doc = Document::default();
        let got = super::super::end::scan(&mut plain.cx(&doc), &mut budget, |tick| {
            read_picks(&b, &asks, tick)
        });
        assert!(matches!(got, Err(OffsetError::Exhausted)), "{last}");
        assert_eq!(budget.used(), plain.charged());
    }
    for last in 1..=all {
        let (mut plain, mut budget) = (PlainCx::new(), Budget::unlimited());
        let doc = Document::default();
        let cx = &mut plain.cx(&doc);
        let stop = cx.stop;
        let mut asked = 0;
        let got = super::super::end::scan(cx, &mut budget, |tick| {
            read_picks(&b, &asks, &mut || {
                asked += 1;
                if asked == last {
                    stop.set();
                }
                tick()
            })
        });
        assert!(matches!(got, Err(OffsetError::Stopped)), "{last}");
        assert_eq!(budget.used(), u64::from(last) - 1);
    }
}

/// The whole rule on picks that come to nothing: the miss is charged, and a grant one unit short
/// of it is told as spent.
#[test]
fn a_miss_is_paid_for() {
    let (b, asks) = prism(24);
    let doc = Document::default();
    let run = |limit: Option<u64>| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let (mut scratch, stop) = (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
        let trace = &scx_brep::op::NoTrace;
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, trace);
        let made = past_flush(&b, &asks, &mut cx).map(|m| m.is_some());
        (made, scratch.charged())
    };
    let (made, whole) = run(None);
    assert!(matches!(made, Ok(false)), "{made:?}");
    assert!(whole > 100, "{whole}");
    let (made, _) = run(Some(whole - 1));
    assert!(matches!(made, Err(OffsetError::Exhausted)), "{made:?}");
}

/// A block's underside in past the rib along its side, and the rib cut in 21 at once: its pieces hang on
/// nothing. Each piece is paid for as it is taken, so a grant of any size ends the read at the unit after it.
#[test]
fn the_pieces_of_a_split_are_paid_for_one_by_one() {
    let doc = Document::default();
    let mut own = PlainCx::new();
    let mut block = |at: [f64; 3], size: [f64; 3]| {
        let f = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&f, size.map(Length::from_mm), &mut own.cx(&doc))
            .unwrap()
            .body
    };
    let stock = block([0.0; 3], [42.0, 18.0, 12.0]);
    let rib = block([0.0, 18.0, 5.0], [42.0, 6.0, 4.0]);
    let mut cut = block([-1.0, -1.0, -1.0], [44.0, 19.0, 11.0]);
    let slots: Vec<Brep> = (1..21)
        .map(|i| block([2.0 * f64::from(i) - 0.5, 17.0, 4.0], [0.5, 8.0, 6.0]))
        .collect();
    let mut run = |a: &Brep, b: &Brep, op| boolean(a, b, op, &mut own.cx(&doc)).unwrap();
    for slot in &slots {
        cut = run(&cut, slot, BooleanOp::Union).body;
    }
    let body = run(&stock, &rib, BooleanOp::Union).body;
    let under = |f: &Face<'_>| f.uses().all(|u| u.start().point().z < 1e-9);
    let under = body.faces().find(under).unwrap().id();
    let split = run(&body, &cut, BooleanOp::Subtract);
    assert_eq!(split.body.lumps().count(), 22);
    let made: Done<Moved> = Done::new(split.body, split.changes, split.report.kind());
    let asks = [(under, Length::from_mm(-10.0))];
    let read = |grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let loose = hung(&body, &asks, &made, &mut Meter::new(&mut budget, stop));
        (budget.used(), loose)
    };
    let stop = Stop::new();
    let (all, loose) = read(u64::MAX, &stop);
    assert_eq!(loose.unwrap(), BTreeSet::from([under]));
    assert!(all > 21, "{all}");
    for grant in 0..all {
        let (used, loose) = read(grant, &stop);
        assert!(loose.is_err_and(|e| e.kind() == ErrorKind::Exhausted));
        assert_eq!(used, grant + 1);
    }
    stop.set();
    let (used, loose) = read(u64::MAX, &stop);
    assert!(used == 0 && loose.is_err_and(|e| e.kind() == ErrorKind::Cancelled));
}
