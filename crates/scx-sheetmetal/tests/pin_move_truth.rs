// Written for solidcorex. Apache-2.0.
//! Pin-move truth tests (80 PM1-2): the scenarios of upstream fixes in the moved pin range, run
//! against scx and judged by closed forms.

#![allow(clippy::unwrap_used, clippy::float_cmp)]

use core::f64::consts::PI;

use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_sheetmetal::SegMeasure;

/// solidcore #22653: a circle of radius 1 about (1e8, 1e8), two half turns, keeps a tight
/// area bound and its sign. Truth: area π.
#[test]
fn a_small_circle_far_from_the_origin_keeps_its_area_sign() {
    let c = Point2::new(1e8, 1e8);
    let (e, w) = (Point2::new(1e8 + 1.0, 1e8), Point2::new(1e8 - 1.0, 1e8));
    let half = |start, end| Segment::Arc {
        centre: c,
        start,
        end,
        sense: Sense::Forward,
    };
    let (a, b) = (half(e, w).area_term(), half(w, e).area_term());
    let (value, within) = (a.value + b.value, a.within + b.within);
    assert!(within < 1e-5, "bound {within}");
    assert!((value - PI).abs() <= within, "{value} within {within}");
    assert!(value - within > 0.0, "sign lost: {value} within {within}");
}
