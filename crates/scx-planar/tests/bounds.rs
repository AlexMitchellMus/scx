// Written for solidcorex. Apache-2.0.
//! Conservative bounds and planar transforms (research 79 DX3), against closed forms: a
//! circle's box is its centre plus or minus the radius, rounded outward; an ellipse's box
//! contains every point of the ellipse; a bulged polyline's box contains each whole
//! supporting circle; and each refusal domain is named. The pin's chord-coordinates case is
//! ported.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic
)]

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    BoundsCause, Segment, Sense, Vertex, bulged_bounds, chord_coordinates, ellipse_bounds,
    point_bounds, scale_point, scale_value, scaled_axis, scaled_positive,
    segment_control_box_dist2, supporting_circle, transform_anchor, transformed_point,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn cause<T>(r: Result<T, scx_planar::BoundsRefusal>) -> BoundsCause {
    match r {
        Err(e) => e.cause,
        Ok(_) => panic!("a refusal was expected"),
    }
}

#[test]
fn a_circles_box_is_its_centre_plus_or_minus_its_radius_rounded_outward() {
    let b = supporting_circle(p(1.0, -2.0), 3.0).unwrap();
    // Exact sums: the box is the closed form widened by at most one ulp.
    assert!(b.min.x <= -2.0 && b.min.x >= (-2.0_f64).next_down().next_down());
    assert!(b.max.x >= 4.0 && b.max.x <= 4.0_f64.next_up().next_up());
    assert!(b.min.y <= -5.0 && b.max.y >= 1.0);
    // An inexact sum is enclosed: 0.1 + 0.2 is not 0.3 and the box holds the real sum.
    let b = supporting_circle(p(0.1, 0.0), 0.2).unwrap();
    assert!(b.max.x >= 0.3_f64.next_down() && b.max.x > 0.1 + 0.2 - 1e-17);
    for (c, r, why) in [
        (p(f64::NAN, 0.0), 1.0, BoundsCause::NonFinitePoint),
        (p(0.0, 0.0), 0.0, BoundsCause::DimensionNotPositive),
        (p(0.0, 0.0), -1.0, BoundsCause::DimensionNotPositive),
        (
            p(0.0, 0.0),
            f64::INFINITY,
            BoundsCause::DimensionNotPositive,
        ),
        (p(f64::MAX, 0.0), f64::MAX, BoundsCause::NotOrdered),
    ] {
        assert_eq!(cause(supporting_circle(c, r)), why, "{c:?} {r}");
    }
}

#[test]
fn points_are_bounded_as_stored() {
    let b = point_bounds(&[p(1.0, 5.0), p(-2.0, 3.0), p(0.5, 9.0)]).unwrap();
    assert_eq!((b.min, b.max), (p(-2.0, 3.0), p(1.0, 9.0)));
    assert_eq!(cause(point_bounds(&[])), BoundsCause::NoPoints);
    assert_eq!(
        cause(point_bounds(&[p(0.0, 0.0), p(0.0, f64::NAN)])),
        BoundsCause::NonFinitePoint
    );
}

#[test]
fn an_ellipses_box_contains_every_point_of_it() {
    let (c, major, ratio) = (p(3.0, -2.0), Vec2::new(4.0, 3.0), 0.5);
    let b = ellipse_bounds(c, major, ratio, 0.0, core::f64::consts::TAU).unwrap();
    for i in 0..720 {
        let t = f64::from(i) * 0.5 * core::f64::consts::PI / 180.0;
        let (s, co) = fmath::sin_cos(t);
        let x = c.x + major.x * co - major.y * ratio * s;
        let y = c.y + major.y * co + major.x * ratio * s;
        assert!(
            b.min.x <= x && x <= b.max.x && b.min.y <= y && y <= b.max.y,
            "t={t}"
        );
    }
    // The L1 bound: half-width |mx| + ratio |my| = 5.5, half-height |my| + ratio |mx| = 5.
    assert!(b.max.x >= 3.0 + 5.5 && b.max.x <= 3.0 + 5.5 + 1e-14);
    assert!(b.max.y >= -2.0 + 5.0 && b.max.y <= -2.0 + 5.0 + 1e-14);
    for (m, r, t0, why) in [
        (Vec2::ZERO, 0.5, 0.0, BoundsCause::EllipseSupport),
        (Vec2::new(1.0, 0.0), 0.0, 0.0, BoundsCause::EllipseSupport),
        (Vec2::new(1.0, 0.0), 1.5, 0.0, BoundsCause::EllipseSupport),
        (
            Vec2::new(1.0, 0.0),
            0.5,
            f64::NAN,
            BoundsCause::EllipseSupport,
        ),
        (
            Vec2::new(f64::NAN, 0.0),
            0.5,
            0.0,
            BoundsCause::NonFinitePoint,
        ),
    ] {
        assert_eq!(cause(ellipse_bounds(c, m, r, t0, 1.0)), why);
    }
}

fn v(x: f64, y: f64, bulge: f64) -> Vertex {
    Vertex { at: p(x, y), bulge }
}

#[test]
fn a_bulged_polyline_is_bounded_by_the_whole_supporting_circle() {
    // The upper half circle of the unit circle, drawn from (1, 0) to (-1, 0) counter-clockwise
    // with bulge 1: the box must hold the whole circle, y down to -1 as well.
    let b = bulged_bounds(
        &[v(1.0, 0.0, 1.0), v(-1.0, 0.0, 0.0)],
        false,
        16,
        usize::MAX,
    )
    .unwrap();
    assert!(b.min.x <= -1.0 && b.max.x >= 1.0 && b.min.y <= -1.0 && b.max.y >= 1.0);
    assert!(b.min.x > -1.0 - 1e-12 && b.max.y < 1.0 + 1e-12);
    // Straight edges give exactly their ends' box.
    let b = bulged_bounds(
        &[v(0.0, 0.0, 0.0), v(2.0, 1.0, 0.0), v(1.0, 3.0, 0.0)],
        false,
        16,
        usize::MAX,
    )
    .unwrap();
    assert_eq!((b.min, b.max), (p(0.0, 0.0), p(2.0, 3.0)));
    // A closed triangle with one bulged edge.
    let b = bulged_bounds(
        &[v(0.0, 0.0, 0.0), v(4.0, 0.0, 0.5), v(4.0, 4.0, 0.0)],
        true,
        16,
        usize::MAX,
    )
    .unwrap();
    assert!(b.min.x <= 0.0 && b.max.y >= 4.0 && b.max.x >= 4.0);
}

#[test]
fn a_bulged_polyline_refuses_each_domain_it_cannot_bound() {
    let a = [v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0)];
    let big = usize::MAX;
    assert_eq!(
        cause(bulged_bounds(&a[..1], false, 16, big)),
        BoundsCause::VertexCount
    );
    assert_eq!(
        cause(bulged_bounds(&a, false, 1, big)),
        BoundsCause::VertexCount
    );
    assert_eq!(
        cause(bulged_bounds(&a, false, 16, 100)),
        BoundsCause::WorkBudget
    );
    assert_eq!(
        BoundsCause::WorkBudget.kind(),
        scx_num::error::ErrorKind::Exhausted
    );
    assert_eq!(
        cause(bulged_bounds(
            &[v(0.0, 0.0, 0.0), v(f64::NAN, 0.0, 0.0)],
            false,
            16,
            big
        )),
        BoundsCause::NonFiniteVertex
    );
    assert_eq!(
        cause(bulged_bounds(
            &[v(0.0, 0.0, 1.5), v(1.0, 0.0, 0.0)],
            false,
            16,
            big
        )),
        BoundsCause::NonFiniteVertex
    );
    assert_eq!(
        cause(bulged_bounds(
            &[v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.5)],
            false,
            16,
            big
        )),
        BoundsCause::OpenTerminalBulge
    );
    assert_eq!(
        cause(bulged_bounds(
            &[v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 0.0, 0.0)],
            true,
            16,
            big
        )),
        BoundsCause::ClosedDuplicate
    );
    assert_eq!(
        cause(bulged_bounds(
            &[v(1.0, 1.0, 0.5), v(1.0, 1.0, 0.0)],
            false,
            16,
            big
        )),
        BoundsCause::ZeroChordBulge
    );
    // A subnormal coordinate with a bulge is not representable as an interval.
    assert_eq!(
        cause(bulged_bounds(
            &[v(0.0, 0.0, 0.5), v(f64::from_bits(1), 0.0, 0.0)],
            false,
            16,
            big
        )),
        BoundsCause::IntervalRange
    );
}

#[test]
fn chord_coordinates_keep_the_aspect_ratio_and_refuse_what_is_not_representable() {
    // c = 1.5 - 0.25 = 1.25; 0.625 / c = 0.5, 0.15625 / c = 0.125.
    assert_eq!(
        chord_coordinates(p(0.875, 0.15625), 0.25, 1.5).unwrap(),
        p(0.5, 0.125)
    );
    assert_eq!(
        chord_coordinates(p(0.25, 0.0), 0.25, 1.5).unwrap(),
        p(0.0, 0.0)
    );
    assert_eq!(
        chord_coordinates(p(1.5, 0.0), 0.25, 1.5).unwrap(),
        p(1.0, 0.0)
    );
    assert_eq!(
        chord_coordinates(p(0.5, -0.125), 0.0, 1.0).unwrap(),
        p(0.5, -0.125)
    );
    for (point, leading, trailing) in [
        (p(0.0, 0.0), 0.0, 0.0),
        (p(0.0, 0.0), 1.0, 0.0),
        (p(f64::NAN, 0.0), 0.0, 1.0),
        (p(0.0, f64::INFINITY), 0.0, 1.0),
        (p(0.0, 0.0), f64::NEG_INFINITY, 1.0),
        (p(0.0, 0.0), 0.0, f64::INFINITY),
        (p(0.0, 0.0), -f64::MAX, f64::MAX),
        (p(f64::MAX, 0.0), -f64::MAX, 0.0),
        (p(0.0, 1.0), 0.0, f64::from_bits(1)),
    ] {
        assert!(
            chord_coordinates(point, leading, trailing).is_err(),
            "{point:?} {leading} {trailing}"
        );
    }
    assert_eq!(
        cause(chord_coordinates(p(0.0, 1.0), 0.0, f64::from_bits(1))),
        BoundsCause::ChordResult
    );
    assert_eq!(
        cause(chord_coordinates(p(0.0, 0.0), 1.0, 0.0)),
        BoundsCause::ChordInputs
    );
}

#[test]
fn scaling_and_translating_round_once() {
    assert_eq!(scale_point(p(1.5, -2.0), 2.0), p(3.0, -4.0));
    assert_eq!(scale_value(3.0, 0.5), 1.5);
    assert_eq!(
        transform_anchor(p(1.0, 2.0), 3.0, Vec2::new(0.5, -1.0)),
        p(3.5, 5.0)
    );
    // One rounding: x * s + t with x s inexact differs from two roundings in the last bit.
    let (x, s, t) = (0.1, 3.0, -0.3);
    assert_eq!(
        transform_anchor(p(x, 0.0), s, Vec2::new(t, 0.0)).x,
        scx_num::eft::fma(x, s, t)
    );
    assert_eq!(
        transformed_point(p(1.0, 1.0), 2.0, Vec2::new(1.0, 1.0)).unwrap(),
        p(3.0, 3.0)
    );
    assert_eq!(
        cause(transformed_point(p(f64::MAX, 0.0), 2.0, Vec2::ZERO)),
        BoundsCause::NonFinitePoint
    );
    assert_eq!(scaled_positive(2.0, 3.0).unwrap(), 6.0);
    assert_eq!(
        cause(scaled_positive(2.0, 0.0)),
        BoundsCause::DimensionNotPositive
    );
    assert_eq!(
        cause(scaled_positive(f64::MAX, 2.0)),
        BoundsCause::DimensionNotPositive
    );
    assert_eq!(
        scaled_axis(Vec2::new(1.0, 2.0), 3.0).unwrap(),
        Vec2::new(3.0, 6.0)
    );
    assert_eq!(
        cause(scaled_axis(Vec2::new(f64::MAX, 0.0), 2.0)),
        BoundsCause::NonFinitePoint
    );
}

/// PF1440 (pin `seg_ctrl_aabb_dist2`): the squared distance to a segment's control box is the
/// box's own (a query beside a line's box, inside a cubic's hull, past a hyperbola's apex), 0
/// for an arc, and never more than the squared distance to any point of the segment.
#[test]
fn a_segments_control_box_bounds_its_distance_from_below() {
    let line = Segment::Line {
        start: p(0.0, 0.0),
        end: p(4.0, 2.0),
    };
    let d = segment_control_box_dist2(&line, p(7.0, 6.0));
    assert!((d - 25.0).abs() <= 25.0 * 1e-14 && d <= 25.0, "{d}");
    let cubic = Segment::Cubic {
        start: p(0.0, 0.0),
        c1: p(1.0, 3.0),
        c2: p(3.0, 3.0),
        end: p(4.0, 0.0),
    };
    assert_eq!(segment_control_box_dist2(&cubic, p(2.0, 1.0)), 0.0);
    let hyperbola = Segment::hyperbola(p(0.0, 0.0), p(2.0, 2.0), p(4.0, 0.0), 2.0).unwrap();
    let bezier = Segment::bezier(&[
        p(0.0, 0.0),
        p(1.0, 2.0),
        p(2.0, -1.0),
        p(3.0, 2.0),
        p(4.0, 0.0),
    ])
    .unwrap();
    let arc = Segment::Arc {
        centre: p(0.0, 0.0),
        start: p(1.0, 0.0),
        end: p(0.0, 1.0),
        sense: Sense::Forward,
    };
    assert_eq!(segment_control_box_dist2(&arc, p(9.0, 9.0)), 0.0);
    for seg in [line, cubic, hyperbola, bezier] {
        for q in [p(-3.0, 1.0), p(2.0, 5.0), p(6.0, -2.0), p(2.0, 0.5)] {
            let lb = segment_control_box_dist2(&seg, q);
            let least = (0..=1000)
                .map(|i| {
                    let a = seg.point_at(f64::from(i) / 1000.0);
                    let (dx, dy) = (a.x - q.x, a.y - q.y);
                    dx * dx + dy * dy
                })
                .fold(f64::INFINITY, f64::min);
            assert!(lb <= least, "{seg:?} {q:?}: {lb} > {least}");
        }
    }
}
