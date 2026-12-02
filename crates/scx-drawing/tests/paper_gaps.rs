// Written for solidcorex. Apache-2.0.
//! Paper strokes (`scx_drawing::paper_gaps`, research 86 IN1) against closed forms: a stroke cut
//! at a crossing line or a box is the stroke less the excluded interval, widened by the margin;
//! an extended stroke reaches `overshoot` past its ends along its own direction.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use scx_drawing::paper_gaps::{PaperError, Piece, centre_cross, cut, extend, projected_ends_apart};
use scx_num::cert::{Basis, Owed};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12, "{a} against {b}");
}

/// The pieces as `(from, to)` along an x-axis stroke, rounded to a trillionth.
fn spans(pieces: &[Piece]) -> Vec<(f64, f64)> {
    let r = |x: f64| (x * 1e12).round() / 1e12;
    pieces.iter().map(|q| (r(q.start.x), r(q.end.x))).collect()
}

fn square(x0: f64, x1: f64, y: f64) -> [Point2; 4] {
    [p(x0, -y), p(x1, -y), p(x1, y), p(x0, y)]
}

#[test]
fn a_crossing_line_cuts_a_gap_of_twice_the_margin() {
    let line = [[p(4.0, -1.0), p(4.0, 1.0)]];
    let c = cut(p(0.0, 0.0), p(10.0, 0.0), &line, &[], 0.5).unwrap();
    assert_eq!(spans(&c.pieces), vec![(0.0, 3.5), (4.5, 10.0)]);
    near(c.pieces[0].distance, 0.0);
    near(c.pieces[1].distance, 4.5);
    assert_eq!(
        c.basis,
        Basis::Sampled {
            owed: Owed::PaperGaps
        }
    );
    // a line that stops short of the stroke, or runs past its end, cuts nothing or the end
    let short = [[p(4.0, 1.0), p(4.0, 2.0)]];
    let c = cut(p(0.0, 0.0), p(10.0, 0.0), &short, &[], 0.5).unwrap();
    assert_eq!(spans(&c.pieces), vec![(0.0, 10.0)]);
    let at_end = [[p(10.0, -1.0), p(10.0, 1.0)]];
    let c = cut(p(0.0, 0.0), p(10.0, 0.0), &at_end, &[], 1.0).unwrap();
    assert_eq!(spans(&c.pieces), vec![(0.0, 9.0)]);
}

#[test]
fn a_box_cuts_its_interval_widened_by_the_margin_whichever_way_it_turns() {
    for reverse in [false, true] {
        let mut b = square(3.0, 5.0, 1.0);
        if reverse {
            b.reverse();
        }
        let c = cut(p(0.0, 0.0), p(10.0, 0.0), &[], &[b], 0.0).unwrap();
        assert_eq!(spans(&c.pieces), vec![(0.0, 3.0), (5.0, 10.0)]);
        let c = cut(p(0.0, 0.0), p(10.0, 0.0), &[], &[b], 1.0).unwrap();
        assert_eq!(spans(&c.pieces), vec![(0.0, 2.0), (6.0, 10.0)]);
        // a box the stroke passes beside, by more than the margin, cuts nothing
        let beside = square(3.0, 5.0, 1.0).map(|q| p(q.x, q.y + 5.0));
        let c = cut(p(0.0, 0.0), p(10.0, 0.0), &[], &[beside], 1.0).unwrap();
        assert_eq!(spans(&c.pieces), vec![(0.0, 10.0)]);
        // a stroke inside a box has nothing left
        let c = cut(p(4.0, 0.0), p(4.5, 0.0), &[], &[b], 0.0).unwrap();
        assert!(c.pieces.is_empty());
    }
}

#[test]
fn an_oblique_box_cuts_where_the_stroke_enters_and_leaves_it() {
    // a diamond of half-diagonal 2 about (5, 0): the stroke along its diagonal is cut at 3 and 7
    let diamond = [p(5.0, -2.0), p(7.0, 0.0), p(5.0, 2.0), p(3.0, 0.0)];
    let c = cut(p(0.0, 0.0), p(10.0, 0.0), &[], &[diamond], 0.0).unwrap();
    assert_eq!(spans(&c.pieces), vec![(0.0, 3.0), (7.0, 10.0)]);
    // a stroke along a chord 1 above: the diamond is |x - 5| + |y| <= 2, so y = 1 meets x in [4, 6]
    let c = cut(p(0.0, 1.0), p(10.0, 1.0), &[], &[diamond], 0.0).unwrap();
    assert_eq!(spans(&c.pieces), vec![(0.0, 4.0), (6.0, 10.0)]);
}

#[test]
fn a_line_along_the_stroke_cuts_its_overlap_and_a_parallel_one_apart_nothing() {
    let along = [[p(2.0, 0.0), p(6.0, 0.0)]];
    let c = cut(p(0.0, 0.0), p(10.0, 0.0), &along, &[], 0.0).unwrap();
    assert_eq!(spans(&c.pieces), vec![(0.0, 2.0), (6.0, 10.0)]);
    let apart = [[p(2.0, 1.0), p(6.0, 1.0)]];
    let c = cut(p(0.0, 0.0), p(10.0, 0.0), &apart, &[], 0.0).unwrap();
    assert_eq!(spans(&c.pieces), vec![(0.0, 10.0)]);
}

#[test]
fn overlapping_cuts_merge_and_the_pieces_add_up() {
    let lines = [
        [p(2.0, -1.0), p(2.0, 1.0)],
        [p(2.5, -1.0), p(2.5, 1.0)],
        [p(8.0, -1.0), p(8.0, 1.0)],
    ];
    let c = cut(p(0.0, 0.0), p(10.0, 0.0), &lines, &[], 0.5).unwrap();
    // cuts [1.5, 2.5] and [2, 3] merge to [1.5, 3]; [7.5, 8.5]
    assert_eq!(spans(&c.pieces), vec![(0.0, 1.5), (3.0, 7.5), (8.5, 10.0)]);
    let kept: f64 = c.pieces.iter().map(|q| q.end.x - q.start.x).sum();
    near(kept, 10.0 - 1.5 - 1.0);
    for q in &c.pieces {
        near(q.distance, q.start.x);
    }
}

#[test]
fn a_cut_refuses_bad_input_by_cause() {
    let a = p(0.0, 0.0);
    let b = p(10.0, 0.0);
    assert_eq!(
        cut(p(f64::NAN, 0.0), b, &[], &[], 0.0).unwrap_err(),
        PaperError::Coordinate
    );
    assert_eq!(
        cut(a, p(2e5, 0.0), &[], &[], 0.0).unwrap_err(),
        PaperError::Coordinate
    );
    for m in [-1.0, 5001.0, f64::NAN] {
        assert_eq!(cut(a, b, &[], &[], m).unwrap_err(), PaperError::Margin);
    }
    assert_eq!(
        cut(a, a, &[], &[], 0.0).unwrap_err(),
        PaperError::Degenerate
    );
    let dot = [[p(1.0, 1.0), p(1.0, 1.0)]];
    assert_eq!(
        cut(a, b, &dot, &[], 0.0).unwrap_err(),
        PaperError::Degenerate
    );
    // a bow tie is not convex
    let bow = [p(0.0, 0.0), p(2.0, 2.0), p(2.0, 0.0), p(0.0, 2.0)];
    assert_eq!(
        cut(a, b, &[], &[bow], 0.0).unwrap_err(),
        PaperError::NotConvex
    );
    let flat = [p(0.0, 0.0), p(1.0, 0.0), p(2.0, 0.0), p(3.0, 0.0)];
    assert_eq!(
        cut(a, b, &[], &[flat], 0.0).unwrap_err(),
        PaperError::NotConvex
    );
}

#[test]
fn a_stroke_extends_past_both_ends_along_itself() {
    let [s, e] = extend(p(0.0, 0.0), p(3.0, 4.0), 5.0).unwrap();
    near(s.x, -3.0);
    near(s.y, -4.0);
    near(e.x, 6.0);
    near(e.y, 8.0);
    assert_eq!(
        extend(p(1.0, 1.0), p(1.0, 1.0), 0.0).unwrap_err(),
        PaperError::Degenerate
    );
    assert_eq!(
        extend(p(0.0, 0.0), p(1.0, 0.0), -1.0).unwrap_err(),
        PaperError::Margin
    );
    assert_eq!(
        extend(p(f64::INFINITY, 0.0), p(1.0, 0.0), 0.0).unwrap_err(),
        PaperError::Coordinate
    );
    // ends far outside the cut's paper range are fine: only finiteness is asked
    assert!(extend(p(0.0, 0.0), p(5e5, 0.0), 1.0).is_ok());
}

#[test]
fn a_centre_mark_is_two_axis_strokes_through_the_centre() {
    let [h, v] = centre_cross(p(10.0, 20.0), 3.0, 2.0).unwrap();
    assert_eq!((h[0], h[1]), (p(5.0, 20.0), p(15.0, 20.0)));
    assert_eq!((v[0], v[1]), (p(10.0, 15.0), p(10.0, 25.0)));
    assert_eq!(
        centre_cross(p(10.0, 20.0), 0.0, 2.0).unwrap_err(),
        PaperError::Circle
    );
    assert_eq!(
        centre_cross(p(99_999.0, 0.0), 3.0, 2.0).unwrap_err(),
        PaperError::Circle
    );
    assert_eq!(
        centre_cross(p(0.0, 0.0), 3.0, 6000.0).unwrap_err(),
        PaperError::Margin
    );
    assert_eq!(
        centre_cross(p(f64::NAN, 0.0), 3.0, 2.0).unwrap_err(),
        PaperError::Coordinate
    );
}

#[test]
fn a_line_along_the_view_direction_projects_to_a_point() {
    let origin = Point3::new(10.0, 0.0, 0.0);
    let axes = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)];
    let q = |x, y, z| Point3::new(x, y, z);
    assert!(!projected_ends_apart(
        origin,
        axes,
        [q(11.0, 2.0, 3.0), q(11.0, 2.0, 9.0)]
    ));
    assert!(projected_ends_apart(
        origin,
        axes,
        [q(11.0, 2.0, 3.0), q(12.0, 2.0, 9.0)]
    ));
}
