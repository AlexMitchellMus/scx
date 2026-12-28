// Written for solidcorex. Apache-2.0.
//! Which screws tell how far round a corner went, and which do not (row `PF10146`).
#![allow(clippy::unwrap_used)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Generator, Procedural, Screw, Surface, Sweep};

use super::{Flank, Turned, rim_at, turned};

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
