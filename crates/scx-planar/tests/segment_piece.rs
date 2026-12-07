// Written for solidcorex. Apache-2.0.
//! [`Segment::contains_piece`] (PF1640): the pin's `Seg2::cubic_contains` tests (#21076,
//! `config_certificates.rs`: `a_cubic_cut_by_a_sketch_crossing_keeps_its_source`,
//! `a_trim_starting_near_a_coordinate_turn_keeps_its_source_in_both_directions`) read on the
//! containment itself, plus the edges of its contract.

#![allow(clippy::panic)]

use scx_num::vector2d::{Point2, Vec2};
use scx_planar::Segment;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn span() -> Segment {
    Segment::cubic(p(0.0, 0.0), p(2.0, 4.0), p(6.0, -1.0), p(8.0, 2.0))
}

fn part(s: &Segment, a: f64, b: f64) -> Segment {
    let Some(piece) = s.part(a, b) else {
        panic!("a proper part of a cubic");
    };
    piece
}

/// Pin `a_cubic_cut_by_a_sketch_crossing_keeps_its_source`: a trimmed span is a piece of
/// its span either way round; moving one inner control makes it not one.
#[test]
fn a_trimmed_cubic_is_a_piece_of_its_span_either_way_round() {
    let span = span();
    let trimmed = part(&span, 0.125, 0.875);
    assert!(span.contains_piece(&trimmed));
    assert!(span.contains_piece(&trimmed.reversed()));
    let Segment::Cubic { start, c1, c2, end } = trimmed else {
        panic!("a trimmed cubic stays cubic");
    };
    let different = Segment::cubic(start, c1 + Vec2::new(0.0, 1.0), c2, end);
    assert!(!span.contains_piece(&different));
}

/// Pin `a_trim_starting_near_a_coordinate_turn_keeps_its_source_in_both_directions`:
/// `x(t) = 3t(1-t)` turns at the trim, so the piece's start is found on `y`.
#[test]
fn a_trim_starting_near_a_coordinate_turn_is_found_in_both_directions() {
    let span = Segment::cubic(p(0.0, 0.0), p(1.0, 0.125), p(1.0, 0.25), p(0.0, 0.375));
    let piece = part(&span, 0.5 + 1.0 / 1_073_741_824.0 /* 2^-30 */, 0.875);
    assert!(span.contains_piece(&piece));
    assert!(span.contains_piece(&piece.reversed()));
}

/// The whole span is a piece of itself, either way round; a piece running off the span, a
/// different cubic, or any segment that is not a cubic is not.
#[test]
fn the_contract_edges() {
    let span = span();
    assert!(span.contains_piece(&span));
    assert!(span.contains_piece(&span.reversed()));
    let start_part = part(&span, 0.0, 0.25);
    assert!(span.contains_piece(&start_part));
    // A piece of the curve extended past t = 1 (its controls from the blossom at [0.5, 1.25]).
    let Segment::Cubic { start, c1, c2, end } = span else {
        unreachable!()
    };
    let blossom = |s: f64, t: f64, u: f64| {
        let ab = start.lerp(c1, s);
        let bc = c1.lerp(c2, s);
        let cd = c2.lerp(end, s);
        ab.lerp(bc, t).lerp(bc.lerp(cd, t), u)
    };
    let (u, v) = (0.5, 1.25);
    let beyond = Segment::cubic(
        blossom(u, u, u),
        blossom(u, u, v),
        blossom(u, v, v),
        blossom(v, v, v),
    );
    assert!(!span.contains_piece(&beyond));
    let other = Segment::cubic(p(0.0, 0.0), p(2.0, 4.1), p(6.0, -1.0), p(8.0, 2.0));
    assert!(!span.contains_piece(&part(&other, 0.25, 0.75)));
    let chord = Segment::line(p(0.0, 0.0), p(8.0, 2.0));
    assert!(!span.contains_piece(&chord));
    assert!(!chord.contains_piece(&chord));
}
