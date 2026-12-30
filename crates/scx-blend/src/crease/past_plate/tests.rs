// Written for solidcorex. Apache-2.0.
//! What is read before a foot is rounded past the floor's sides (row PF10786): which side of a wall
//! the foot is on, wherever the wall's axis has its origin, how far a wall may lean, what the readings
//! cost and how they halt, and what tells that a step harmed the body.

#![allow(clippy::panic, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_testkit::bodies::made;

use super::*;

/// How far the axis below leans off z towards x: half of what a square wall may.
const LEAN: f64 = 5e-10;

fn free() -> (Budget, Stop) {
    (Budget::unlimited(), Stop::new())
}

fn at(x: f64, y: f64) -> Point3<Ivl> {
    Point3::new(x, y, 0.0).map(Ivl::from)
}

/// The rim of a cylinder of radius 10 on the floor `z = 0` at `x = 10`, seen from points before and past
/// it, on both sides of its material, its axis stored from the floor or from 4e10 away along it.
#[test]
fn the_side_of_a_leaning_cylinder_is_the_same_from_any_origin() {
    let axis = Vec3::new(LEAN, 0.0, 1.0);
    for far in [0.0, 4e10, -4e10] {
        let origin = Point3::ORIGIN + axis * far;
        for inside in [true, false] {
            let told = |x: f64| past((origin, axis, inside), at(10.0, 0.0), at(x, 0.0), 0.0);
            let sign = if inside { 1.0 } else { -1.0 };
            for (x, want) in [(0.0, -100.0), (9.0, -10.0), (11.0, 10.0)] {
                let got = told(x);
                let want = want * sign;
                assert!(
                    (got.lo - want).abs() < 1e-3 && (got.hi - want).abs() < 1e-3,
                    "{far:e} {inside} {x}: {got:?}"
                );
            }
        }
    }
}

/// The same lean moves a wall nothing on a small part and more than the resolution on a large one.
#[test]
fn a_lean_is_held_over_the_height_carried() {
    let axis = Vec3::new(LEAN, 0.0, 1.0);
    let cylinder = Continued::Cone {
        origin: Point3::ORIGIN,
        axis,
        radius: 10.0,
        tan: 0.0,
        inside: true,
    };
    let plane = Continued::Plane {
        at: Point3::ORIGIN,
        normal: Vec3::new(1.0, 0.0, LEAN),
    };
    for wall in [cylinder, plane] {
        assert!(wall.square(Vec3::Z));
        for tall in [20.0, 1e5] {
            let moved = leans(&wall, Vec3::Z, tall);
            assert!(
                moved >= LEAN * tall && moved < 1.001 * LEAN * tall,
                "{moved:e}"
            );
        }
    }
}

/// A foot of `n` boxes along `y` in `[-1, 1]`, at `x = 0`.
fn row(n: usize) -> Boxes {
    let (mut budget, stop) = free();
    let step = 2.0 / n as f64;
    let pieces = (0..n)
        .map(|k| {
            let y = -1.0 + step * k as f64;
            Point3::new(Ivl::new(0.0, 0.1), Ivl::new(y, y + step), Ivl::from(0.0))
        })
        .collect();
    Boxes::over(pieces, &mut budget, &stop).unwrap()
}

/// A wall clear of the foot is told from the one box of all, one it touches or that cuts it from the few
/// boxes there, however finely the foot is divided. No short grant, and no stop, is taken for an
/// answer.
#[test]
fn a_foot_twice_as_divided_is_asked_little_more() {
    let clear = |p: Point3<Ivl>| p.x - Ivl::from(5.0);
    // past the last box alone
    let miss = |p: Point3<Ivl>| p.y - Ivl::from(1.0 - 1e-9);
    let mut last = 0;
    for n in [64, 128, 256] {
        let foot = row(n);
        let (mut budget, stop) = free();
        assert_eq!(
            foot.all_below(clear, &mut budget, &stop).unwrap(),
            Told::Yes
        );
        assert_eq!(budget.used(), 1);
        let (mut budget, stop) = free();
        let told = foot.all_below(miss, &mut budget, &stop).unwrap();
        assert_eq!(told, Told::Open);
        let work = budget.used();
        assert!(work < 20, "{n}: {work}");
        assert!(last == 0 || work <= last + 2, "{n}: {work} after {last}");
        last = work;
        for grant in 0..work {
            let short = foot.all_below(miss, &mut Budget::new(grant), &stop);
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{n} {grant}"
            );
        }
        stop.set();
        let stopped = foot.all_below(miss, &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)));
    }
}

/// A plate whose outline has `n` sides, 1 high, and its top.
fn plate(n: usize) -> (Brep, FaceId) {
    let doc = Document::default();
    let at = |i: usize| {
        let a = std::f64::consts::TAU * (i % n) as f64 / n as f64;
        Point2::new(20.0 * scx_num::fmath::cos(a), 20.0 * scx_num::fmath::sin(a))
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let top = body
        .faces()
        .map(scx_brep::Face::id)
        .find(|f| crate::runout::outward(&body, *f).is_some_and(|n| n.z > 0.5))
        .unwrap();
    (body, top)
}

/// The outline of a floor of twice the sides costs twice the work, every call of it can be the one that
/// ends it, and a rim that is not the floor's is paid for as the walk that misses it.
#[test]
fn an_outline_is_followed_once() {
    let mut last = 0;
    for n in [12, 24, 48] {
        let (body, top) = plate(n);
        let rim = body.face(top).unwrap().uses().last().unwrap().edge().id();
        let frame = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
        let run = |rim: EdgeId, most: usize| {
            let mut calls = 0;
            let mut step = || {
                let on = calls < most;
                calls += usize::from(on);
                on.then_some(())
            };
            let up = (&BTreeSet::new(), 0.0);
            let floor = [top];
            let found =
                crate::fill_past_rim::outline_at(&body, &floor, rim, &frame, up, &mut step);
            (found, calls)
        };
        let (found, calls) = run(rim, usize::MAX);
        let (region, along, _) = found.unwrap();
        assert_eq!((region.outer().segments().len(), along.len()), (n, n));
        assert_eq!(along[0], rim);
        assert!(last == 0 || calls == 2 * last, "{n}: {calls} after {last}");
        last = calls;
        for most in 0..calls {
            assert!(run(rim, most).0.is_none(), "{n} {most}");
        }
        // an edge of the bottom
        let far = body
            .edges()
            .find(|e| {
                e.ends()
                    .iter()
                    .all(|v| body.vertex(*v).unwrap().point().z == 0.0)
            })
            .unwrap()
            .id();
        let (found, calls) = run(far, usize::MAX);
        assert!(found.is_none());
        assert_eq!(calls, n);
    }
}

/// What a step may not do to the body, told of its history: a vertex, or a line drawn on the floor, that is
/// gone or another after.
#[test]
fn what_a_step_loses_is_told() {
    let (body, _) = plate(5);
    let none = EntityChanges::<EdgeId>::default();
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let one = edges[3];
    let mut removed = none.clone();
    removed.removed.push(one);
    let told = |steps: [&EntityChanges<EdgeId>; 3], near: Near, live: [bool; 3], moved: bool| {
        let (mut budget, stop) = free();
        let was = edges
            .iter()
            .map(|e| (*e, if *e == one { near } else { Near::Clear }, 1));
        let [a, b, c] = live.map(|l| move |e: EdgeId| l || e != one);
        // the one is as it was where it is there and `moved` does not say otherwise
        let same = [live[0] && !moved, live[2] && !moved].map(|s| move |e: EdgeId| s || e != one);
        let [d, e] = &same;
        nothing_lost(was, steps, [&a, &b, &c], [d, e], &mut budget, &stop).unwrap()
    };
    let ask = |steps, near, live| told(steps, near, live, false);
    let there = [true; 3];
    // one that is there and another than it was: only one that ends on a rim may be
    assert!(!told([&none; 3], Near::Clear, there, true));
    assert!(told([&none; 3], Near::Ends, there, true));
    assert!(ask([&none; 3], Near::Clear, there));
    for near in [Near::Clear, Near::Ends] {
        assert!(!ask([&removed, &none, &none], near, [false; 3]), "{near:?}");
        assert!(
            !ask([&none, &none, &removed], near, [true, true, false]),
            "{near:?}"
        );
        // the round's own doing
        assert!(
            ask([&none, &removed, &none], near, [true, false, false]),
            "{near:?}"
        );
    }
    assert!(ask([&removed, &none, &none], Near::Taken, [false; 3]));
    let (mut budget, stop) = free();
    assert!(regions_kept(&body, &body, &mut budget, &stop).unwrap());
    let work = budget.used();
    let short = regions_kept(&body, &body, &mut Budget::new(work - 1), &stop);
    assert!(matches!(short, Err(InsertError::Exhausted(_))));
    stop.set();
    let stopped = regions_kept(&body, &body, &mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(InsertError::Stopped)));
    // a second solid that is gone after
    let doc = Document::default();
    let frame = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let other = made::cylinder(&frame, Length::from_mm(1.0), Length::from_mm(1.0), &doc);
    let (settings, mut scratch) = (scx_brep::op::Settings::new(), scx_brep::op::Scratch::new());
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    let two = boolean(&body, &other.unwrap().body, BooleanOp::Union, &mut cx).unwrap();
    assert_eq!(solids(&two.body), 2);
    let kept = |a: &Brep, b: &Brep| regions_kept(a, b, &mut Budget::unlimited(), &stop).unwrap();
    assert!(kept(&two.body, &two.body));
    assert!(!kept(&two.body, &body));
}
