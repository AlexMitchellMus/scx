// Written for solidcorex. Apache-2.0.
//! SH6: a contour flange's profile moved a depth through the sheet, judged against closed forms:
//! each joint where the shifted lines and circles meet, each line a depth from its own.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_PI_3;

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_sheetmetal::{ContourRefusal, ContourSide, offset_contour};

const SMOOTH: f64 = 1e-6;
const T: f64 = 2.0;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: Point2, b: Point2) -> Segment {
    Segment::Line { start: a, end: b }
}

fn arc(centre: Point2, start: Point2, end: Point2, sense: Sense) -> Segment {
    Segment::Arc {
        centre,
        start,
        end,
        sense,
    }
}

fn ends(s: &Segment) -> (Point2, Point2) {
    (s.start(), s.end())
}

/// Every shifted piece starts where the one before it ends: one point, not two near ones.
fn end_to_end(out: &[Segment]) {
    for (a, b) in out.iter().zip(out.iter().skip(1)) {
        assert_eq!(a.end(), b.start(), "{out:?}");
    }
}

/// A line along x to (10, 0) meets, at a right angle, a quarter turn of radius 10 about the
/// origin up to (0, 10). With the material on the right the line's surface is y = 1 and the
/// arc's the circle of radius 9, so they cross at (√80, 1): the line ends there, and the arc runs
/// from there to (0, 9). With the material on the left: y = −1 and radius 11, crossing at
/// (√120, −1).
#[test]
fn a_sharp_corner_at_an_arc_meets_where_the_shifted_line_and_circle_cross() {
    let segs = [
        line(p(0.0, 0.0), p(10.0, 0.0)),
        arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
    ];
    let out = offset_contour(&segs, 1.0, T, ContourSide::Right, SMOOTH).unwrap();
    end_to_end(&out);
    let (a, b) = ends(&out[0]);
    assert!(a.distance(p(0.0, 1.0)) < 1e-12, "{a:?}");
    assert!(b.distance(p(80f64.sqrt(), 1.0)) < 1e-12, "{b:?}");
    let Segment::Arc {
        centre,
        start,
        end,
        sense,
    } = out[1]
    else {
        panic!("{out:?}")
    };
    assert_eq!((centre, sense), (p(0.0, 0.0), Sense::Forward));
    assert!((start.distance(centre) - 9.0).abs() < 1e-12, "{start:?}");
    assert!(end.distance(p(0.0, 9.0)) < 1e-12, "{end:?}");

    let out = offset_contour(&segs, 1.0, T, ContourSide::Left, SMOOTH).unwrap();
    end_to_end(&out);
    let (a, b) = ends(&out[0]);
    assert!(a.distance(p(0.0, -1.0)) < 1e-12, "{a:?}");
    assert!(b.distance(p(120f64.sqrt(), -1.0)) < 1e-12, "{b:?}");
    let (start, end) = ends(&out[1]);
    assert!((start.distance(p(0.0, 0.0)) - 11.0).abs() < 1e-12);
    assert!(end.distance(p(0.0, 11.0)) < 1e-12, "{end:?}");
}

/// Two quarter turns of radius 10 meeting at a right angle at (10, 0): up round the origin from
/// (0, −10), then on round (10, 10) to (20, 10). With the material on the right both surfaces
/// are circles of radius 9, whose centres are 10√2 apart: they cross at (5 ± k, 5 ∓ k) with
/// k = √15.5, and the one by the corner is (5 + k, 5 − k).
#[test]
fn a_sharp_corner_between_two_arcs_meets_where_the_shifted_circles_cross() {
    let segs = [
        arc(p(0.0, 0.0), p(0.0, -10.0), p(10.0, 0.0), Sense::Forward),
        arc(p(10.0, 10.0), p(10.0, 0.0), p(20.0, 10.0), Sense::Forward),
    ];
    let out = offset_contour(&segs, 1.0, T, ContourSide::Right, SMOOTH).unwrap();
    end_to_end(&out);
    let k = 15.5f64.sqrt();
    let meet = p(5.0 + k, 5.0 - k);
    let (a, b) = ends(&out[0]);
    assert!(a.distance(p(0.0, -9.0)) < 1e-12, "{a:?}");
    assert!(b.distance(meet) < 1e-12, "{b:?}");
    let (_, e) = ends(&out[1]);
    assert!(e.distance(p(19.0, 10.0)) < 1e-12, "{e:?}");
}

/// Two lines meet on the bisector `corner + depth·(n₁ + n₂)/(1 + n₁·n₂)`: at a right angle at
/// (9, 1), and at any angle a depth from both drawn lines.
#[test]
fn lines_meet_a_depth_from_both() {
    let ell = [
        line(p(0.0, 0.0), p(10.0, 0.0)),
        line(p(10.0, 0.0), p(10.0, 10.0)),
    ];
    let out = offset_contour(&ell, 1.0, T, ContourSide::Right, SMOOTH).unwrap();
    assert!(out[0].end().distance(p(9.0, 1.0)) < 1e-12, "{out:?}");
    end_to_end(&out);
    // Turning 60°, and the other way round, 0.7 deep: the joint lies 0.7 from each line, on
    // the side away from the material.
    let (s, c) = fmath::sin_cos(FRAC_PI_3);
    let turn = p(10.0 + 10.0 * c, 10.0 * s);
    for (side, sign) in [(ContourSide::Right, 1.0), (ContourSide::Left, -1.0)] {
        let segs = [line(p(0.0, 0.0), p(10.0, 0.0)), line(p(10.0, 0.0), turn)];
        let out = offset_contour(&segs, 0.7, T, side, SMOOTH).unwrap();
        let j = out[0].end();
        assert!((j.y - sign * 0.7).abs() < 1e-12, "{j:?}");
        // Distance from the second line, signed to its left.
        let d = turn - p(10.0, 0.0);
        let off = (d.x * (j.y - 0.0) - d.y * (j.x - 10.0)) / d.length();
        assert!((off - sign * 0.7).abs() < 1e-12, "{off}");
    }
}

/// A depth of 0 gives the profile back; lines turning back, an arc thinner than the sheet, an
/// empty profile and a free-form piece are refused, each where it is.
#[test]
fn bad_profiles_are_refused_where_they_fail() {
    let ell = [
        line(p(0.0, 0.0), p(10.0, 0.0)),
        line(p(10.0, 0.0), p(10.0, 10.0)),
    ];
    assert_eq!(
        offset_contour(&ell, 0.0, T, ContourSide::Right, SMOOTH),
        Ok(ell.to_vec())
    );
    let back = [
        line(p(0.0, 0.0), p(10.0, 0.0)),
        line(p(10.0, 0.0), p(0.0, 0.0)),
    ];
    assert_eq!(
        offset_contour(&back, 1.0, T, ContourSide::Right, SMOOTH),
        Err(ContourRefusal::TurnsBack { joint: 1 })
    );
    // Material inside a radius 1.5 arc, the sheet 2 thick: the inner face would pass the axis.
    let thin = [arc(p(0.0, 0.0), p(1.5, 0.0), p(0.0, -1.5), Sense::Reversed)];
    assert_eq!(
        offset_contour(&thin, 0.4, T, ContourSide::Right, SMOOTH),
        Err(ContourRefusal::RadiusTooSmall { piece: 0 })
    );
    assert_eq!(
        offset_contour(&[], 1.0, T, ContourSide::Right, SMOOTH),
        Err(ContourRefusal::Empty)
    );
    let curve = [
        line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::cubic(p(10.0, 0.0), p(12.0, 0.0), p(14.0, 2.0), p(14.0, 4.0)),
    ];
    assert_eq!(
        offset_contour(&curve, 1.0, T, ContourSide::Right, SMOOTH),
        Err(ContourRefusal::FreeForm { piece: 1 })
    );
    // A line shorter than its shifted joints leave it.
    let short = [
        line(p(0.0, 0.0), p(10.0, 0.0)),
        line(p(10.0, 0.0), p(10.0, 0.5)),
        line(p(10.0, 0.5), p(0.0, 0.5)),
    ];
    assert_eq!(
        offset_contour(&short, 1.0, T, ContourSide::Right, SMOOTH),
        Err(ContourRefusal::LineTooShort { piece: 1 })
    );
}
