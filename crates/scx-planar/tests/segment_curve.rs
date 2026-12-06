// Written for solidcorex. Apache-2.0.
//! A checked segment as the curve layer's curve and extent (PF1638): `Segment::to_curve` puts
//! the segment's start at the extent's start, and its `point_at(s)` at the fraction `s` of the
//! extent, for every kind and both senses.
#![allow(clippy::panic)]

use scx_curve::Curve2;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::{Bezier, Segment};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// `seg`'s curve at every quarter of its extent is `seg.point_at` there within `tol`.
fn follows(seg: &Segment, tol: f64) {
    let (curve, over) = match seg.to_curve() {
        Ok(c) => c,
        Err(e) => panic!("{seg:?} has a curve: {e:?}"),
    };
    for k in 0..=4 {
        let s = f64::from(k) / 4.0;
        let t = over.min() + s * (over.max() - over.min());
        let (a, b) = (curve.point(t), seg.point_at(s));
        assert!(
            (a.x - b.x).abs() <= tol && (a.y - b.y).abs() <= tol,
            "{seg:?} at {s}: curve {a:?}, segment {b:?}"
        );
    }
}

#[test]
fn every_kind_follows_its_segment_over_its_extent() {
    let at = |phi: f64| {
        let (s, c) = scx_num::fmath::sin_cos(phi);
        p(1.0 + 2.0 * c, -1.0 + 2.0 * s)
    };
    let (centre, major, ratio) = (p(1.0, 2.0), Vec2::new(3.0, 1.0), 0.4);
    let on_ellipse = |phi: f64| {
        let (s, c) = scx_num::fmath::sin_cos(phi);
        centre + major * c + major.perp() * (ratio * s)
    };
    let five = match Bezier::new(&[
        p(0.0, 0.0),
        p(1.0, 2.0),
        p(2.0, -1.0),
        p(3.0, 2.5),
        p(4.0, 0.5),
        p(5.0, 1.0),
    ]) {
        Ok(b) => b,
        Err(e) => panic!("a Bézier of degree 5: {e:?}"),
    };
    let segs = [
        Segment::line(p(0.1, 0.2), p(3.7, -1.3)),
        Segment::arc(p(1.0, -1.0), at(0.3), at(2.0), Sense::Forward),
        Segment::arc(p(1.0, -1.0), at(0.3), at(2.0), Sense::Reversed),
        Segment::arc(p(1.0, -1.0), at(3.0), at(-3.0), Sense::Forward),
        Segment::circle_from(p(-3.0, 4.0), 2.0, UnitVec2::Y, Sense::Forward),
        Segment::circle_from(p(-3.0, 4.0), 2.0, UnitVec2::Y, Sense::Reversed),
        Segment::ellipse(
            centre,
            major,
            ratio,
            [on_ellipse(0.2), on_ellipse(2.9)],
            Sense::Forward,
        ),
        Segment::ellipse(
            centre,
            major,
            ratio,
            [on_ellipse(2.0), on_ellipse(-2.5)],
            Sense::Reversed,
        ),
        Segment::cubic(p(0.0, 0.0), p(1.0, 1.0), p(2.0, 1.0), p(3.0, 0.0)),
        Segment::Conic {
            start: p(0.0, 0.0),
            apex: p(1.0, 1.0),
            end: p(2.0, 0.0),
            weight: 2.5,
        },
        Segment::Bezier(five),
    ];
    for seg in &segs {
        follows(seg, 1e-13);
    }
}

#[test]
fn the_curve_kind_is_the_segment_s_own() {
    let line = Segment::line(p(0.0, 0.0), p(1.0, 0.0)).to_curve();
    assert!(matches!(line, Ok((Curve2::Line(_), _))), "{line:?}");
    let circle = Segment::circle(p(0.0, 0.0), 1.0, Sense::Forward).to_curve();
    assert!(matches!(circle, Ok((Curve2::Circle(_), _))), "{circle:?}");
    let cubic = Segment::cubic(p(0.0, 0.0), p(1.0, 1.0), p(2.0, 1.0), p(3.0, 0.0)).to_curve();
    assert!(matches!(cubic, Ok((Curve2::Nurbs(_), _))), "{cubic:?}");
}

#[test]
fn a_line_with_no_length_has_no_curve() {
    assert!(Segment::line(p(1.0, 1.0), p(1.0, 1.0)).to_curve().is_err());
}
