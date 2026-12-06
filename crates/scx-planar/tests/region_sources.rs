// Written for solidcorex. Apache-2.0.
//! [`scx_planar::boolean_with_sources`]: each answer segment names the operand segments it
//! lies on, whole where it is all of one (the pin's `planar_regions_boolean_with_history`,
//! whose `InputBoundary` is [`SegmentSource`]). Each expectation is read off the drawing:
//! which input edge a piece of the answer's outline runs along and whether it runs its
//! full length.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    LoopId, Region, RegionOp, RegionPiece, Segment, SegmentSource, Which, boolean_chorded,
    boolean_with_sources,
};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    let pts = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    Region::new(segs, vec![], res()).unwrap()
}

fn disc(c: Point2, r: f64) -> Region {
    Region::new(vec![Segment::circle(c, r, Sense::Forward)], vec![], res()).unwrap()
}

fn run(a: &[&Region], b: &[&Region], op: RegionOp) -> Vec<RegionPiece> {
    let traced =
        boolean_with_sources(a, b, op, res(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    // The same answer as without sources, segment for segment.
    let plain = boolean_chorded(a, b, op, res(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(traced.len(), plain.len());
    for (t, q) in traced.iter().zip(&plain) {
        assert_eq!(t.region.outer().segments(), q.region.outer().segments());
        assert_eq!(t.region.holes().len(), q.region.holes().len());
        assert!(q.sources.is_none());
        let s = t.sources.as_ref().unwrap();
        assert_eq!(s.outer.len(), t.region.outer().segments().len());
        assert_eq!(s.holes.len(), t.region.holes().len());
        for (h, l) in s.holes.iter().zip(t.region.holes()) {
            assert_eq!(h.len(), l.segments().len());
        }
    }
    traced
}

fn src(
    operand: Which,
    region: usize,
    in_loop: LoopId,
    segment: usize,
    whole: bool,
) -> SegmentSource {
    SegmentSource {
        operand,
        region,
        in_loop,
        segment,
        whole,
    }
}

/// The sources of the outer segment of `piece` that starts at `at`.
fn outer_from(piece: &RegionPiece, at: Point2) -> Vec<SegmentSource> {
    let segs = piece.region.outer().segments();
    let i = segs
        .iter()
        .position(|s| s.start().distance(at) < 1e-9)
        .unwrap_or_else(|| panic!("no segment from {at:?} in {segs:?}"));
    piece.sources.as_ref().unwrap().outer[i].clone()
}

use LoopId::{Hole, Outer};
use Which::{A, B};

/// Two overlapping squares united: the bottom and top runs are joined across the overlap
/// and lie on both squares' edges, part of each; the far sides are whole edges.
#[test]
fn overlapping_squares_name_both_edges_on_the_joined_runs() {
    let (a, b) = (rect(0.0, 0.0, 10.0, 10.0), rect(5.0, 0.0, 15.0, 10.0));
    let out = run(&[&a], &[&b], RegionOp::Union);
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert_eq!(r.region.outer().segments().len(), 4);
    assert_eq!(
        outer_from(r, p(0.0, 0.0)),
        vec![src(A, 0, Outer, 0, false), src(B, 0, Outer, 0, false)]
    );
    assert_eq!(outer_from(r, p(15.0, 0.0)), vec![src(B, 0, Outer, 1, true)]);
    assert_eq!(
        outer_from(r, p(15.0, 10.0)),
        vec![src(A, 0, Outer, 2, false), src(B, 0, Outer, 2, false)]
    );
    assert_eq!(outer_from(r, p(0.0, 10.0)), vec![src(A, 0, Outer, 3, true)]);
}

/// Regions of one operand are told apart by index; a second operand that is empty leaves
/// every edge whole.
#[test]
fn an_empty_operand_leaves_every_edge_whole() {
    let (a, b) = (rect(0.0, 0.0, 1.0, 1.0), rect(3.0, 0.0, 4.0, 1.0));
    let out = run(&[&a, &b], &[], RegionOp::Union);
    assert_eq!(out.len(), 2);
    for r in &out {
        let s = r.sources.as_ref().unwrap();
        let region = usize::from(r.region.outer().segments()[0].start().x > 2.0);
        for (i, seg) in s.outer.iter().enumerate() {
            assert_eq!(seg.len(), 1);
            assert_eq!(seg[0].operand, A);
            assert_eq!(seg[0].region, region);
            assert!(seg[0].whole, "{i}: {seg:?}");
        }
    }
}

/// A disc cut from a square is a hole whose one segment is the whole circle; a disc
/// crossing the square's side leaves arcs that are parts of the circle and a side cut in
/// two.
#[test]
fn a_circle_is_whole_as_a_hole_and_part_where_it_crosses() {
    let a = rect(0.0, 0.0, 10.0, 10.0);
    let out = run(&[&a], &[&disc(p(5.0, 5.0), 2.0)], RegionOp::Subtract);
    let s = out[0].sources.as_ref().unwrap();
    assert_eq!(s.holes, vec![vec![vec![src(B, 0, Outer, 0, true)]]]);
    assert!(s.outer.iter().flatten().all(|x| x.operand == A && x.whole));
    // Crossing the right side x = 10.
    let out = run(&[&a], &[&disc(p(10.0, 5.0), 2.0)], RegionOp::Subtract);
    let r = &out[0];
    let s = r.sources.as_ref().unwrap();
    assert!(s.holes.is_empty());
    let sides: Vec<&Vec<SegmentSource>> = s.outer.iter().filter(|x| x[0].operand == A).collect();
    let arcs: Vec<&Vec<SegmentSource>> = s.outer.iter().filter(|x| x[0].operand == B).collect();
    assert_eq!(arcs, vec![&vec![src(B, 0, Outer, 0, false)]]);
    assert_eq!(sides.len(), 5);
    assert_eq!(
        sides.iter().filter(|x| x[0].segment == 1).count(),
        2,
        "the right side in two"
    );
    assert!(sides.iter().all(|x| x[0].whole == (x[0].segment != 1)));
}

/// Coinciding edges are named from both operands, each whole where the edges are equal.
#[test]
fn equal_squares_intersected_name_both_whole() {
    let a = rect(0.0, 0.0, 1.0, 1.0);
    let out = run(&[&a], &[&a], RegionOp::Intersect);
    let s = out[0].sources.as_ref().unwrap();
    for (i, seg) in s.outer.iter().enumerate() {
        let k = out[0].region.outer().segments()[i];
        let j = (0..4)
            .find(|&j| a.outer().segments()[j].start().distance(k.start()) < 1e-12)
            .unwrap();
        assert_eq!(
            seg,
            &vec![src(A, 0, Outer, j, true), src(B, 0, Outer, j, true)]
        );
    }
}

/// A hole of an operand keeps its loop's name.
#[test]
fn a_hole_of_an_operand_is_named_by_its_loop() {
    let ring = Region::new(
        rect(0.0, 0.0, 10.0, 10.0).outer().segments().to_vec(),
        vec![vec![Segment::circle(p(5.0, 5.0), 2.0, Sense::Reversed)]],
        res(),
    )
    .unwrap();
    let out = run(&[&ring], &[&rect(20.0, 0.0, 21.0, 1.0)], RegionOp::Union);
    let r = out.iter().find(|r| !r.region.holes().is_empty()).unwrap();
    assert_eq!(
        r.sources.as_ref().unwrap().holes,
        vec![vec![vec![src(A, 0, Hole(0), 0, true)]]]
    );
}

/// An ellipse arc is an exact atom (PF1378): a square over the upper half cuts the lower arc
/// at `y = -1`; the answer's ellipse runs from one cut to the other through the whole upper
/// arc (one curve, joined where nothing else meets, as a circle's arcs are), so it lies on
/// both operand arcs and is all of neither.
#[test]
fn an_ellipse_arc_is_whole_or_part_on_the_exact_ellipse() {
    let (ea, eb) = (4.0, 2.0);
    let major = Vec2::new(ea, 0.0);
    let half = |from: Point2, to: Point2| {
        Segment::ellipse(p(0.0, 0.0), major, eb / ea, [from, to], Sense::Forward)
    };
    let e = Region::new(
        vec![half(p(ea, 0.0), p(-ea, 0.0)), half(p(-ea, 0.0), p(ea, 0.0))],
        vec![],
        res(),
    )
    .unwrap();
    let out = run(&[&e], &[&rect(-5.0, -1.0, 5.0, 3.0)], RegionOp::Intersect);
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].basis, None);
    let s = out[0].sources.as_ref().unwrap();
    assert!(
        s.outer.contains(&vec![
            src(A, 0, Outer, 0, false),
            src(A, 0, Outer, 1, false)
        ]),
        "{s:?}"
    );
    assert!(s.outer.contains(&vec![src(B, 0, Outer, 0, false)]), "{s:?}");
    // the area: the ellipse above y = -1, pi a b less the cap below it,
    // a b (acos(y/b) - (y/b) sqrt(1 - (y/b)^2)) at y/b = 1/2
    let cap = ea * eb * (core::f64::consts::FRAC_PI_3 - 0.5 * 0.75_f64.sqrt());
    let truth = core::f64::consts::PI * ea * eb - cap;
    let area = out[0].region.area();
    assert!((area - truth).abs() <= 1e-9 * truth, "{area} {truth}");
}

// The pin's `planar_regions_boolean_with_history` tests (solidcore-ops tests/prism.rs).

/// The pin's `planar_boolean_history_names_the_original_clipped_boundary`.
#[test]
fn the_pins_clipped_boundary_names_each_original_edge_as_a_part() {
    let a = rect(0.0, 0.0, 10.0, 10.0);
    let b = rect(5.0, -5.0, 15.0, 5.0);
    let out = run(&[&a], &[&b], RegionOp::Intersect);
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert!((r.region.area() - 25.0).abs() < 1e-9);
    assert_eq!(r.region.outer().segments().len(), 4);
    assert_eq!(outer_from(r, p(5.0, 0.0)), vec![src(A, 0, Outer, 0, false)]);
    assert_eq!(
        outer_from(r, p(10.0, 0.0)),
        vec![src(A, 0, Outer, 1, false)]
    );
    assert_eq!(
        outer_from(r, p(10.0, 5.0)),
        vec![src(B, 0, Outer, 2, false)]
    );
    assert_eq!(outer_from(r, p(5.0, 5.0)), vec![src(B, 0, Outer, 3, false)]);
    assert!(r.region.holes().is_empty());
}

/// The pin's `coincident_planar_boundaries_keep_both_operands_sources` (a union).
#[test]
fn the_pins_coincident_union_keeps_both_operands() {
    let a = rect(0.0, 0.0, 10.0, 10.0);
    let out = run(&[&a], &[&a], RegionOp::Union);
    assert_eq!(out.len(), 1);
    assert!((out[0].region.area() - 100.0).abs() < 1e-9);
    for (i, k) in out[0].region.outer().segments().iter().enumerate() {
        let j = (0..4)
            .find(|&j| a.outer().segments()[j].start().distance(k.start()) < 1e-12)
            .unwrap();
        assert_eq!(
            out[0].sources.as_ref().unwrap().outer[i],
            vec![src(A, 0, Outer, j, true), src(B, 0, Outer, j, true)]
        );
    }
}

/// The pin's `planar_boundary_history_follows_reversal_holes_and_canonical_order`: an outer
/// loop given clockwise is named by the slots as given.
#[test]
fn the_pins_reversed_outer_and_hole_are_named_by_their_given_slots() {
    let outer: Vec<Segment> = rect(0.0, 0.0, 10.0, 10.0).outer().segments().to_vec();
    let backwards: Vec<Segment> = outer.iter().rev().map(Segment::reversed).collect();
    let hole: Vec<Segment> = rect(2.0, 2.0, 4.0, 4.0).outer().segments().to_vec();
    let a = Region::new(backwards.clone(), vec![hole.clone()], res()).unwrap();
    assert!(a.outer_reversed() && a.holes_reversed() == [true]);
    let out = run(&[&a], &[&rect(-1.0, -1.0, 11.0, 11.0)], RegionOp::Intersect);
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert!((r.region.area() - 96.0).abs() < 1e-9);
    let s = r.sources.as_ref().unwrap();
    let same = |x: &Segment, y: &Segment| {
        x.start().distance(y.start()) < 1e-9 && x.end().distance(y.end()) < 1e-9
    };
    for (segs, sources, in_loop, given) in [
        (r.region.outer().segments(), &s.outer, Outer, &backwards),
        (r.region.holes()[0].segments(), &s.holes[0], Hole(0), &hole),
    ] {
        assert_eq!(segs.len(), sources.len());
        for (seg, source) in segs.iter().zip(sources) {
            assert_eq!(source.len(), 1);
            let o = source[0];
            assert_eq!(
                (o.operand, o.region, o.in_loop, o.whole),
                (A, 0, in_loop, true)
            );
            let original = &given[o.segment];
            assert!(
                same(seg, original) || same(seg, &original.reversed()),
                "{seg:?} {original:?}"
            );
        }
    }
}

/// The pin's `empty_planar_operand_history_keeps_exact_input_slots_and_geometry`.
#[test]
fn the_pins_empty_first_operand_keeps_the_second_whole() {
    let a = rect(0.0, 0.0, 10.0, 10.0);
    let out = run(&[], &[&a], RegionOp::Union);
    assert_eq!(out.len(), 1);
    assert!((out[0].region.area() - 100.0).abs() < 1e-12);
    for (i, k) in out[0].region.outer().segments().iter().enumerate() {
        let j = (0..4)
            .find(|&j| a.outer().segments()[j].start().distance(k.start()) < 1e-12)
            .unwrap();
        assert_eq!(
            out[0].sources.as_ref().unwrap().outer[i],
            vec![src(B, 0, Outer, j, true)]
        );
    }
    assert!(run(&[], &[&a], RegionOp::Intersect).is_empty());
}

/// The pin's `clipped_merged_planar_boundaries_never_keep_removed_contributors`: the bottom
/// and top runs never name the right rectangle the intersection removed.
#[test]
fn the_pins_clipped_merged_boundary_names_only_the_kept_region() {
    let a = [rect(0.0, 0.0, 5.0, 10.0), rect(5.0, 0.0, 10.0, 10.0)];
    let b = rect(-1.0, -1.0, 2.0, 11.0);
    let out = run(&[&a[0], &a[1]], &[&b], RegionOp::Intersect);
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert!((r.region.area() - 20.0).abs() < 1e-9);
    assert_eq!(outer_from(r, p(0.0, 0.0)), vec![src(A, 0, Outer, 0, false)]);
    assert_eq!(outer_from(r, p(2.0, 0.0)), vec![src(B, 0, Outer, 1, false)]);
    assert_eq!(
        outer_from(r, p(2.0, 10.0)),
        vec![src(A, 0, Outer, 2, false)]
    );
    assert_eq!(outer_from(r, p(0.0, 10.0)), vec![src(A, 0, Outer, 3, true)]);
}

/// The pin's `circular_readback_pieces_never_claim_the_other_authored_half`. scx joins the
/// two co-circular halves into one circle (nothing else meets them), so its one segment
/// names both halves, each a part: neither half is claimed whole.
#[test]
fn the_pins_two_half_circles_read_back_as_one_circle_naming_both_halves() {
    let c = p(0.0, 0.0);
    let circle = Region::new(
        vec![
            Segment::arc(c, p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
            Segment::arc(c, p(-5.0, 0.0), p(5.0, 0.0), Sense::Forward),
        ],
        vec![],
        res(),
    )
    .unwrap();
    let out = run(
        &[&circle],
        &[&rect(-10.0, -10.0, 10.0, 10.0)],
        RegionOp::Intersect,
    );
    assert_eq!(out.len(), 1);
    let r = &out[0];
    assert!((r.region.area() - 25.0 * core::f64::consts::PI).abs() < 1e-7);
    assert_eq!(
        r.sources.as_ref().unwrap().outer,
        vec![vec![src(A, 0, Outer, 0, false), src(A, 0, Outer, 1, false)]]
    );
}
