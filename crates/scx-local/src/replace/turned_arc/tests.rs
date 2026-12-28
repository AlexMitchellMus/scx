// Written for solidcorex. Apache-2.0.
//! Which screws tell how far round a corner went, and which do not (row `PF10146`).
#![allow(clippy::unwrap_used)]

use core::f64::consts::TAU;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Generator, Procedural, Screw, Surface, Sweep};

use super::enclosed::exactly;
use super::{Flank, Turned, clear_of, half_plane, rim_at, turned, witnesses};

const TOL: f64 = 1e-5;

/// The sweep of the line from `origin` along `direction`, `v` over `over`, about `z` at `pitch`,
/// for six turns from `first`.
fn flank(origin: Point3, direction: Vec3, over: [f64; 2], pitch: f64, first: f64) -> Flank {
    let ext = |[a, b]: [f64; 2]| Extent1d::new(a, b).unwrap();
    let screw = Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        pitch,
        ext([first, first + 6.0 * TAU]),
        None,
        Resolution::DEFAULT,
    )
    .unwrap();
    let line = Generator::Line { origin, direction };
    let sweep = Sweep::from_generator(&line, ext(over), screw).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let read = Flank::of(&s, TOL, &mut budget, &stop).unwrap();
    read.unwrap()
}

/// A thread's flank, 2.5 to 3 from the axis, `lower` than it is, charted from `first`.
fn thread(lower: f64, pitch: f64, first: f64) -> Flank {
    let from = Point3::new(2.5, 0.0, -lower);
    flank(from, Vec3::new(1.0, 0.0, 0.3), [0.0, 0.5], pitch, first)
}

/// What `was` tells between its place `a` and the place of `now` at `b`, no face moved.
fn told(was: &Flank, now: &Flank, a: [f64; 2], b: [f64; 2]) -> Option<Turned> {
    let [a, b] = [a, b].map(|[u, v]| Point2::new(u, v));
    let places = [was.surface.point(a), now.surface.point(b)];
    let axis = (Point3::ORIGIN, Vec3::Z);
    turned([was, now], 0.0, axis, places, [(a, 0.0), (b, 0.0)], TOL)
}

/// Whole turns are counted on this side of the axis, and the sheet past it is told from it.
#[test]
fn a_threads_flank_counts_turns_and_tells_its_opposite_sheet() {
    let t = thread(0.0, 1.0, 0.0);
    let near = told(&t, &t, [0.5, 0.2], [0.5 + TAU + 1.0, 0.4]).unwrap();
    let turn = |u: f64| super::screw(&t.surface).unwrap().turn_at(u);
    let way = turn(0.5 + TAU + 1.0) - turn(0.5);
    assert!(!near.past_axis && (near.way - way).abs() < 1e-9 && way > TAU);
    // `v = -5.3` is 2.8 from the axis on its other side
    assert!(told(&t, &t, [0.5, 0.2], [1.0, -5.3]).unwrap().past_axis);
    // too near the axis to say
    assert_eq!(told(&t, &t, [0.5, 0.2], [1.0, -2.5]), None);
}

/// A line that passes the axis by 1 goes round it by 127 degrees between its ends and never past
/// it: no turn is read from such a sweep.
#[test]
fn a_generator_beside_the_axis_tells_nothing() {
    let t = flank(Point3::new(0.0, 1.0, 0.0), Vec3::X, [-2.0, 2.0], 1.0, 0.0);
    assert!(t.half.is_none());
    assert_eq!(told(&t, &t, [0.0, 2.0], [0.0, -2.0]), None);
}

/// The same surface with its generator a pitch lower and its turns counted one on: neither this
/// side nor the true opposite sheet is told by the two together, as each tells it alone.
#[test]
fn another_chart_of_the_same_flank_tells_nothing() {
    let (t, shifted) = (thread(0.0, 1.0, 0.0), thread(1.0, 1.0, 0.0));
    let (this, opposite) = ([1.0 + TAU, 0.4], [1.0 + TAU, -5.3]);
    // `u` is the angle but for a small part of a span's own
    let same = shifted.surface.point(Point2::new(1.0 + TAU, 0.4));
    assert!(same.distance(t.surface.point(Point2::new(1.0, 0.4))) < 1e-2);
    for b in [this, opposite] {
        assert!(told(&t, &t, [0.5, 0.2], b).is_some());
        assert!(told(&shifted, &shifted, [0.5, 0.2], b).is_some());
        assert_eq!(told(&t, &shifted, [0.5, 0.2], b), None);
        assert_eq!(told(&shifted, &t, [0.5, 0.2], b), None);
    }
}

/// A line through the axis sweeps a helicoid, both halves of it the face's own: the one is not past
/// the axis from the other, though each counts turns on its side. The same line kept to one side has
/// the other half on its extension alone.
#[test]
fn a_sheet_through_the_axis_has_no_side_past_it() {
    let over = |range| flank(Point3::ORIGIN, Vec3::X, range, 1.0, 0.0);
    let (whole, part) = (over([-2.0, 2.0]), over([0.5, 2.0]));
    assert!(whole.half.is_some() && !whole.one_side && part.one_side);
    assert_eq!(told(&whole, &whole, [0.0, 1.0], [0.0, -1.0]), None);
    assert!(
        told(&part, &part, [0.0, 1.0], [0.0, -1.0])
            .unwrap()
            .past_axis
    );
    // a face that reaches the axis is on no side of it either
    let to_axis = over([0.0, 2.0]);
    assert_eq!(told(&to_axis, &to_axis, [0.0, 1.0], [0.0, -1.0]), None);
    for t in [&whole, &part, &to_axis] {
        let near = told(t, t, [0.0, 1.0], [TAU, 1.5]).unwrap();
        let way = super::screw(&t.surface).unwrap().turn_at(TAU);
        assert!(!near.past_axis && (near.way - way).abs() < 1e-9);
    }
}

/// A section whose ends are both past the axis may still come over to this side between them. It is
/// past the axis as a whole only where it is clear of it all the way, over its own span: what the
/// curve does beyond that is no part of it.
#[test]
fn a_section_is_past_the_axis_only_where_it_stays_clear_of_it() {
    let line = |points: &[[f64; 3]]| {
        let last = points.len() - 1;
        let mut knots = vec![0.0];
        knots.extend((0..=last).map(|k| f64::from(u32::try_from(k).unwrap())));
        knots.push(f64::from(u32::try_from(last).unwrap()));
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
        ))
    };
    let clear = |c: &Curve, over: [f64; 2], limit: u64| {
        let span = Extent1d::new(over[0], over[1]).unwrap();
        let axis = (Point3::ORIGIN, Vec3::Z);
        clear_of(c, span, axis, TOL, &mut Budget::new(limit), &Stop::new())
    };
    // out to -3, over to +1 and back
    let back = line(&[
        [-3.0, 0.1, 0.0],
        [1.0, 0.0, 0.0],
        [-3.0, -0.1, 0.0],
        [-3.0, 1.0, 0.0],
    ]);
    assert!(!clear(&back, [0.0, 2.0], 9).unwrap());
    assert!(clear(&back, [2.0, 3.0], 9).unwrap());
    // round the axis by most of a turn, never nearer than 1.5
    let round = line(&[
        [-3.0, 0.0, 0.0],
        [0.0, -3.0, 0.0],
        [3.0, 0.0, 0.0],
        [0.0, 3.0, 0.0],
    ]);
    assert!(clear(&round, [0.0, 3.0], 3).unwrap());
    assert!(clear(&round, [0.0, 3.0], 2).is_err());
    assert!(!clear(&round, [0.0, 4.0], 9).unwrap());
}

/// Where one turn stands off the next by no more than the places, their feet or the nets may be off,
/// a chart a whole turn on looks the same: no turn is counted.
#[test]
fn turns_too_near_to_tell_apart_are_not_counted() {
    let (a, b) = ([0.0, 0.2], [TAU, 0.2]);
    let (t, shifted) = (
        thread(0.0, 0.5 * TOL, 0.0),
        thread(0.5 * TOL, 0.5 * TOL, 0.0),
    );
    assert_eq!(told(&t, &shifted, a, b), None);
    assert_eq!(told(&t, &t, a, b), None);
    let t = thread(0.0, 1.0, 0.0);
    assert!(told(&t, &t, a, b).is_some());
    // the next turn is 0.95 off along the normal
    let off = |gap| Flank { gap, ..t.clone() };
    assert!(told(&off(0.1), &off(0.1), a, b).is_some());
    assert_eq!(told(&off(0.3), &t, a, b), None);
    assert_eq!(told(&t, &off(0.3), a, b), None);
    let feet = |off: f64| {
        let [a, b] = [a, b].map(|[u, v]| Point2::new(u, v));
        let places = [a, b].map(|p| t.surface.point(p));
        let axis = (Point3::ORIGIN, Vec3::Z);
        turned([&t, &t], 0.0, axis, places, [(a, 0.0), (b, off)], TOL)
    };
    assert!(feet(0.1).is_some() && feet(0.3).is_none());
}

/// `2^k`.
fn two_to(k: u32) -> f64 {
    (0..k).fold(1.0, |x, _| x * 2.0)
}

/// The axis's point moved far along the axis changes nothing of what is on which side: a line through
/// the axis is not clear of it, nor on one side, where the rounding along the axis is all that is left
/// of its middle; one truly clear is, as long as the rounding is less than what is asked.
#[test]
fn a_far_point_of_the_axis_clears_nothing() {
    let z = Vec3::new(1.0, 1.0, 1.0).normalized().unwrap().as_vec();
    let line = |[a, b]: [Vec3; 2]| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ends = vec![a.to_array(), b.to_array()];
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, ends, None).unwrap()))
    };
    let across = Vec3::new(-1.0, 1.0, 0.0);
    let aside = Vec3::new(3.0, 3.0, -6.0);
    let span = Extent1d::new(0.0, 1.0).unwrap();
    let read = |ends: [Vec3; 2], far: f64| {
        let axis = (Point3::new(-far, -far, -far), z);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let clear = clear_of(&line(ends), span, axis, TOL, &mut budget, &stop).unwrap();
        let points = ends.into_iter().map(exactly);
        let (_, one) = half_plane(points, axis, [TOL; 2], &mut budget, &stop).unwrap();
        (clear, one)
    };
    for k in [0, 10, 20, 30, 36, 38, 40, 42, 50] {
        let far = if k == 0 { 0.0 } else { two_to(k) };
        for size in [1.0, 1e-2, 1e-4] {
            let through = [across * size, across * -size];
            assert_eq!(read(through, far), (false, false), "2^{k}, {size}");
        }
        // 7.3 from the axis, along a line in one plane with it
        let beside = [aside, aside * 2.0];
        let known = k <= 30;
        let got = read(beside, far);
        assert!(got == (true, true) || !known && !got.1, "2^{k}: {got:?}");
    }
}

/// A chart a whole pitch on, far out along the axis: the two sweeps read alike there, to the last bit,
/// and no turn is counted. Near by they are told apart, and one flank's own turns are counted.
#[test]
fn a_chart_a_pitch_on_is_not_a_turn_far_out() {
    let pitch = 1.0 / two_to(13);
    let at = |z: f64, pitch: f64| {
        let from = Point3::new(2.5, 0.0, z);
        flank(from, Vec3::new(1.0, 0.0, 0.3), [0.0, 0.5], pitch, 0.0)
    };
    let (a, b) = ([0.0, 0.25], [TAU, 0.25]);
    for far in [0.0, two_to(36), two_to(40), two_to(44)] {
        let (t, shifted) = (at(far, pitch), at(far - pitch, pitch));
        assert_eq!(told(&t, &shifted, a, b), None, "{far}");
        assert_eq!(told(&shifted, &t, a, b), None, "{far}");
    }
    let near = at(0.0, pitch);
    assert!(told(&near, &near, a, b).is_some());
    let (far, shifted) = (at(1e6, 1.0), at(1e6 - 1.0, 1.0));
    assert!(told(&far, &far, a, b).is_some());
    assert_eq!(told(&far, &shifted, a, b), None);
}

/// Of two flanks each may tell one corner and miss the other: then neither tells both.
#[test]
fn one_flank_tells_both_places_or_none_does() {
    let [f, g] = [3, 5].map(FaceId::from_raw);
    let this = Turned {
        way: 0.2,
        past_axis: false,
    };
    let past = Turned {
        way: 3.0,
        past_axis: true,
    };
    let both = |a: &[(FaceId, Turned)], b: &[(FaceId, Turned)], far| witnesses([a, b], far);
    assert_eq!(both(&[(f, this)], &[(g, this)], false), []);
    assert_eq!(both(&[(f, past)], &[(g, past)], true), []);
    assert_eq!(both(&[(f, this), (g, this)], &[(g, this)], false), [g]);
    assert_eq!(both(&[(f, past)], &[(f, past), (g, past)], true), [f]);
    assert_eq!(both(&[(f, this)], &[(f, past)], false), []);
    assert_eq!(both(&[(f, this)], &[(f, past)], true), []);
    // one that does not agree at a place takes the other's word away
    assert_eq!(both(&[(f, this), (g, past)], &[(f, this)], false), []);
    assert_eq!(both(&[], &[(f, this)], false), []);
}

/// A generator of many stored points is walked twice, a unit for each block of 64 before it is read:
/// a stop set inside the list, on either walk, or a short grant ends it at the next block.
#[test]
fn a_long_generator_is_left_where_it_is_stopped() {
    let walk = |limit: u64, at: Option<usize>| {
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        let read = AtomicUsize::new(0);
        let points = (0..1000_u32).map(|k| {
            if Some(read.fetch_add(1, Ordering::Relaxed)) == at {
                stop.set();
            }
            exactly(Vec3::new(2.5 + 1e-3 * f64::from(k), 0.0, 0.0))
        });
        let axis = (Point3::ORIGIN, Vec3::Z);
        let made = half_plane(points, axis, [TOL; 2], &mut budget, &stop);
        (
            made.ok().map(|(half, one)| half.is_some() && one),
            read.load(Ordering::Relaxed),
        )
    };
    assert_eq!(walk(32, None), (Some(true), 2000));
    // the block's first point is taken from the list before its unit is asked for
    assert_eq!(walk(2, None), (None, 129));
    assert_eq!(walk(17, None), (None, 1065));
    assert_eq!(walk(32, Some(100)), (None, 129));
    assert_eq!(walk(32, Some(1100)), (None, 1129));
}

/// Two pitches within the tolerance over one turn part by more over the turns told.
#[test]
fn a_pitch_is_compared_over_every_turn() {
    let (t, steeper) = (thread(0.0, 1.0, 0.0), thread(0.0, 1.0 + 0.4 * TOL, 0.0));
    assert!(told(&t, &steeper, [0.5, 0.2], [1.0, 0.4]).is_some());
    let far = [1.0 + 4.0 * TAU, 0.4];
    assert_eq!(told(&t, &steeper, [0.5, 0.2], far), None);
}

/// Flanks of one corner that do not agree tell nothing, whichever comes first.
#[test]
fn a_corner_takes_no_flanks_word_against_anothers() {
    let t = |way, past_axis| Turned { way, past_axis };
    let (one, next, past) = (t(1.0, false), t(1.0 + TAU, false), t(1.0, true));
    assert_eq!(Turned::agreed(&[one, t(1.01, false)]), Some(one));
    for other in [next, past] {
        assert_eq!(Turned::agreed(&[one, other]), None);
        assert_eq!(Turned::agreed(&[other, one]), None);
    }
    assert_eq!(Turned::agreed(&[]), None);
}

/// A post of radius 5 and height 10, its seam at `(5, 0)`, less the block from `from` of `size`.
fn cut_post(from: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let at = |[x, y, z]: [f64; 3]| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let (r, h) = (Length::from_mm(5.0), Length::from_mm(10.0));
    let post = scx_make::cylinder(&at([0.0; 3]), r, h, cx).unwrap().body;
    let tool = scx_make::block(&at(from), size.map(Length::from_mm), cx).unwrap();
    boolean(&post, &tool.body, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The vertex of `b` at `(5, 0, z)`, an end of the post's seam.
fn seams_end(b: &Brep, z: f64) -> VertexId {
    let at = Point3::new(5.0, 0.0, z);
    let v = b.vertices().find(|v| v.point().distance(at) < 1e-6);
    v.unwrap().id()
}

/// The two arcs either side of a seam's end are one rim's where the one face goes on from the first
/// to the second round one circle, however the two are stored. A whole rim has one edge there, and
/// a step at the seam an arc and a line of two faces: neither is a pair. The star's edges are
/// charged, and a stop is seen first.
#[test]
fn a_seams_end_is_between_two_parts_of_one_rim() {
    let rim = |b: &Brep, v, budget: &mut Budget| rim_at(b, v, TOL, budget, &Stop::new());
    // a slot across the rim's far side leaves one arc of it, cut in two by the seam
    let slotted = cut_post([-6.0, -1.0, 8.0], [2.0, 2.0, 4.0]);
    let (top, foot) = (seams_end(&slotted, 10.0), seams_end(&slotted, 0.0));
    let mut spent = Budget::unlimited();
    let [a, b] = rim(&slotted, top, &mut spent).unwrap().unwrap();
    assert!(a != b && spent.used() == 3);
    for turned in [vec![], vec![a], vec![b], vec![a, b]] {
        let mut d = slotted.edit();
        for &e in &turned {
            d.turn_edge(e);
        }
        let body = d.finish(&Document::default()).unwrap().0;
        let pair = rim(&body, top, &mut Budget::unlimited()).unwrap();
        assert_eq!(pair, Some([a, b]), "{turned:?}");
    }
    assert_eq!(rim(&slotted, foot, &mut spent).unwrap(), None);
    // half the post cut down to 8, the step along the seam's own plane
    let stepped = cut_post([-6.0, 0.0, 8.0], [12.0, 6.0, 4.0]);
    let step = seams_end(&stepped, 8.0);
    assert_eq!(rim(&stepped, step, &mut spent).unwrap(), None);

    assert!(rim(&slotted, top, &mut Budget::new(2)).is_err());
    let stop = Stop::new();
    stop.set();
    let mut none = Budget::unlimited();
    assert!(rim_at(&slotted, top, TOL, &mut none, &stop).is_err());
}
