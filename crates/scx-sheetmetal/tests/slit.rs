// Written for solidcorex. Apache-2.0.
//! SH6: a tear relief's slit along a zone's end, and whether two circles are one hole, judged
//! against where the outline's corners lie.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::vector2d::{Point2, Vec2};
use scx_planar::Segment;
use scx_sheetmetal::{Anchor, Circle, Outline, PanelId, Rigid2, same_circle, tear_slit};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Outline {
    let c = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Segment::Line {
            start: c[i],
            end: c[(i + 1) % 4],
        })
        .collect();
    Outline::of_segments(segs, Vec::new()).unwrap()
}

/// A flange 30 long along its anchor (its chart's x) and 20 out from it (its chart's y), laid in
/// the flat with its anchor's start at (0, 5), so the flange lies out toward +y from y = 5.
fn flange() -> (Anchor, Outline, Rigid2) {
    let ends = Anchor {
        panel: PanelId::new(1),
        origin: p(0.0, 0.0),
        dir: Vec2::new(1.0, 0.0),
    };
    (
        ends,
        rect(0.0, 0.0, 30.0, 20.0),
        Rigid2::new(0.0, Vec2::new(0.0, 5.0)).unwrap(),
    )
}

/// At each end of the flange's anchor, the slit starts its depth back from where the zone's end
/// meets the running panel and reaches out to the flange's far corner on that end's line.
#[test]
fn a_slit_reaches_from_its_depth_back_to_the_far_corner() {
    let (ends, outline, place) = flange();
    let at_end = tear_slit(
        p(30.0, 0.0),
        p(30.0, 5.0),
        2.0,
        &ends,
        30.0,
        &outline,
        &place,
    );
    assert_eq!(at_end, Some([p(30.0, -2.0), p(30.0, 25.0)]));
    let at_start = tear_slit(p(0.0, 0.0), p(0.0, 5.0), 1.5, &ends, 0.0, &outline, &place);
    assert_eq!(at_start, Some([p(0.0, -1.5), p(0.0, 25.0)]));
}

/// No slit without a way, without a corner on the end's line, without a corner past its start,
/// or with an input that is not a number.
#[test]
fn no_slit_where_nothing_reaches_out() {
    let (ends, outline, place) = flange();
    let slit = |from: Point2, to: Point2, depth: f64, at: f64| {
        tear_slit(from, to, depth, &ends, at, &outline, &place)
    };
    assert_eq!(slit(p(30.0, 0.0), p(30.0, 0.0), 2.0, 30.0), None);
    assert_eq!(slit(p(12.0, 0.0), p(12.0, 5.0), 2.0, 12.0), None);
    assert_eq!(slit(p(30.0, 40.0), p(30.0, 45.0), 2.0, 30.0), None);
    assert_eq!(slit(p(f64::NAN, 0.0), p(30.0, 5.0), 2.0, 30.0), None);
    assert_eq!(slit(p(30.0, 0.0), p(30.0, 5.0), 2.0, f64::NAN), None);
}

/// Two circles are one hole when their centres and their radii are each nearer than the
/// tolerance; not a number is never one.
#[test]
fn circles_are_one_hole_within_the_tolerance() {
    let c = |x: f64, y: f64, radius: f64| Circle {
        centre: p(x, y),
        radius,
    };
    assert!(same_circle(
        c(1.0, 2.0, 3.0),
        c(1.0 + 4e-7, 2.0 - 3e-7, 3.0 + 9e-7),
        1e-6
    ));
    assert!(!same_circle(
        c(1.0, 2.0, 3.0),
        c(1.0 + 7e-7, 2.0 + 8e-7, 3.0),
        1e-6
    ));
    assert!(!same_circle(
        c(1.0, 2.0, 3.0),
        c(1.0, 2.0, 3.0 + 2e-6),
        1e-6
    ));
    assert!(!same_circle(c(1.0, 2.0, 3.0), c(1.0, 2.0, 3.0), 0.0));
    assert!(!same_circle(c(1.0, 2.0, 3.0), c(1.0, 2.0, f64::NAN), 1e-6));
    assert!(!same_circle(c(1.0, 2.0, 3.0), c(1.0, 2.0, 3.0), f64::NAN));
}
