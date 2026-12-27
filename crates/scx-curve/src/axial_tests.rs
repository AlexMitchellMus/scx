// Written for solidcorex. Apache-2.0.
//! The pin's `cylinder_axial_extent` unit tests (solidcore-kernel `eval/query.rs`), read on
//! the curves of the face's boundary.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::{AxialExtent, AxialRange};
use crate::conic::{Circle, Ellipse};
use crate::curve::Curve;
use crate::error::CurveError;
use crate::line::Line;

const TAU: f64 = core::f64::consts::TAU;
const PI: f64 = core::f64::consts::PI;

fn up() -> scx_num::vector3d::UnitVec3 {
    Vec3::new(0.0, 0.0, 1.0).normalized().unwrap()
}

fn ivl(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The radius-100 circle at `z = 0`, the cylinder's bottom rim.
fn bottom(r: f64) -> Curve {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap())
}

fn outward(r: AxialRange) -> Option<[f64; 2]> {
    r.outward(&mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn extent(curves: &[(&Curve, Extent1d)], tol: f64) -> AxialExtent {
    let mut r = AxialRange::new(Point3::ORIGIN, up(), tol).unwrap();
    for (c, over) in curves {
        r.add(c, *over).unwrap();
    }
    r.extent().unwrap()
}

/// The pin's `cylinder_axial_extent_finds_elliptical_rim_peak_for_conic_and_nurbs`: the top
/// rim `p(t) = (100 cos t, 100 sin t, 200 - 20 sin t)` of a radius-100 cylinder reaches
/// `z = 220` at `t = 3 pi / 2`. As an ellipse over the whole turn and over `[pi, 2 pi]` (both
/// ends and the chord at `z = 200`), and as three rational quadratic arcs where the peak is
/// inside the third arc (neither an end nor its middle), the range is `[0, 220]`.
#[test]
fn an_elliptical_rim_reaches_its_peak_as_a_conic_and_as_nurbs() {
    let r_y = fmath::hypot(100.0, 20.0);
    let f = Frame::new(
        Point3::new(0.0, 0.0, 200.0),
        Vec3::new(1.0, 0.0, 0.0).cross(Vec3::new(0.0, 100.0 / r_y, -20.0 / r_y)),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let top = Curve::Ellipse(
        Ellipse::new(
            f,
            Length::from_mm(100.0),
            Length::from_mm(r_y),
            Sense::Forward,
        )
        .unwrap(),
    );
    let rim = bottom(100.0);
    // The ellipse is the one asked: its point at 3 pi / 2 is the peak.
    let peak = top.point(1.5 * PI);
    assert!((peak.z - 220.0).abs() < 1e-9, "{peak:?}");
    for over in [ivl(0.0, TAU), ivl(PI, TAU)] {
        let e = extent(&[(&rim, ivl(0.0, TAU)), (&top, over)], 1e-5);
        assert!(e.within_tolerance, "{e:?}");
        assert!(
            e.range[0].abs() < 1e-9 && (e.range[1] - 220.0).abs() < 1e-9,
            "{over:?}: {e:?}"
        );
    }

    // The same ellipse as three exact 120-degree rational quadratic arcs.
    let s3 = 3.0_f64.sqrt();
    let w = 0.5;
    let pt = |x: f64, y: f64| [x, y, 200.0 - 0.2 * y];
    let points = vec![
        pt(100.0, 0.0),
        pt(100.0, 100.0 * s3),
        pt(-50.0, 50.0 * s3),
        pt(-200.0, 0.0),
        pt(-50.0, -50.0 * s3),
        pt(100.0, -100.0 * s3),
        pt(100.0, 0.0),
    ];
    let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 3.]).unwrap();
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0];
    let nurbs = Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(weights)).unwrap(),
    ));
    let e = extent(&[(&rim, ivl(0.0, TAU)), (&nurbs, ivl(0.0, 3.0))], 1e-5);
    assert!(e.within_tolerance, "{e:?}");
    assert!(
        e.range[0].abs() < 1e-9 && (e.range[1] - 220.0).abs() <= 1e-5,
        "{e:?}"
    );
}

/// The pin's `cylinder_axial_extent_reports_capped_subdivision_and_unreadable_edges` (its
/// capped half): 4000 asymmetric quadratic arches, each peak (about 11.1429) off its middle,
/// need more halvings than the budget, and the answer says it is not within the tolerance.
/// (Its unreadable half, an edge with no curve, has no scx counterpart: every edge of a body
/// has its curve or is collapsed.)
#[test]
fn a_spline_past_the_halving_budget_is_not_within_tolerance() {
    let spans = 4000usize;
    let mut knots = vec![0.0, 0.0, 0.0];
    for i in 1..spans {
        knots.push(i as f64);
        knots.push(i as f64);
    }
    knots.extend([spans as f64; 3]);
    let mut points = vec![[10.0, 0.0, 10.0]];
    for i in 0..spans {
        let end = if i % 2 == 0 { 10.5 } else { 10.0 };
        points.push([10.0, 0.0, 12.0]);
        points.push([10.0, 0.0, end]);
    }
    let top = Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap(),
    ));
    let rim = bottom(10.0);
    let e = extent(
        &[(&rim, ivl(0.0, TAU)), (&top, ivl(0.0, spans as f64))],
        1e-5,
    );
    assert!(!e.within_tolerance, "capped subdivision must say so: {e:?}");
    // One arch alone is read to the tolerance: its peak is the quadratic's top,
    // 10 (1 - s)^2 + 24 s (1 - s) + 10.5 s^2 at s = 4/7 (546/49).
    let one = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[10.0, 0.0, 10.0], [10.0, 0.0, 12.0], [10.0, 0.0, 10.5]],
            None,
        )
        .unwrap(),
    ));
    let e = one
        .axial_extent(ivl(0.0, 1.0), Point3::ORIGIN, up(), 1e-9)
        .unwrap();
    let s: f64 = 4.0 / 7.0;
    let peak = 10.0 * (1.0 - s) * (1.0 - s) + 24.0 * s * (1.0 - s) + 10.5 * s * s;
    assert!(e.within_tolerance, "{e:?}");
    assert_eq!(e.range[0], 10.0);
    assert!(
        e.range[1] <= peak && peak - e.range[1] <= 1e-9,
        "{e:?} vs {peak}"
    );
}

/// A line's range is its ends; a tilted circle's is its centre's height plus and minus its
/// radius times the sine of its tilt (closed form, no halving).
#[test]
fn lines_and_tilted_circles_read_in_closed_form() {
    let line =
        Curve::Line(Line::new(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.0, 1.0, 2.0)).unwrap());
    let e = line
        .axial_extent(ivl(-1.0, 2.0), Point3::ORIGIN, up(), 1e-9)
        .unwrap();
    assert_eq!(e.range, [line.point(-1.0).z, line.point(2.0).z]);
    let tilt = 0.3_f64;
    let f = Frame::new(
        Point3::new(0.0, 0.0, 5.0),
        Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt)),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Curve::Circle(Circle::new(f, Length::from_mm(4.0), Sense::Reversed).unwrap());
    let e = c
        .axial_extent(ivl(0.0, TAU), Point3::ORIGIN, up(), 1e-9)
        .unwrap();
    let amp = 4.0 * fmath::sin(tilt);
    assert!(
        (e.range[0] - (5.0 - amp)).abs() < 1e-12 && (e.range[1] - (5.0 + amp)).abs() < 1e-12,
        "{e:?}"
    );
    assert!(e.within_tolerance);
}

/// A circle square to the axis has one height: no range, but a place along the axis.
#[test]
fn one_height_is_no_range() {
    let mut level = AxialRange::new(Point3::new(0.0, 0.0, -2.0), up(), 1e-9).unwrap();
    assert_eq!(outward(level.clone()), None);
    level.add(&bottom(3.0), ivl(0.0, TAU)).unwrap();
    let [lo, hi] = outward(level).unwrap();
    assert!(lo < 2.0 && 2.0 < hi && hi - lo < 3e-9, "{lo} {hi}");
    let e = bottom(3.0).axial_extent(ivl(0.0, TAU), Point3::ORIGIN, up(), 1e-9);
    assert_eq!(e, None);
    assert!(AxialRange::new(Point3::ORIGIN, up(), 0.0).is_none());
}

/// Two opposite quarters of one cylinder whose heights run into each other by less than the
/// tolerance: each range met is short of its curve, `[0, 0]` and `[1.2, 1.2]` of the tolerance, and
/// looks a gap away from the other. The outward ones hold both curves and overlap.
#[test]
fn an_outward_range_holds_what_the_range_met_is_short_of() {
    const TOL: f64 = 1e-5;
    let d = 2.0_f64.sqrt();
    let (a, w) = (d / (1.0 + d), (1.0 + d) / 3.0);
    let quarter = |side: f64, heights: [f64; 4]| {
        let xy = [[1.0, 0.0], [1.0, a], [a, 1.0], [0.0, 1.0]];
        let points = xy.iter().zip(heights);
        let points = points.map(|(p, h)| [side * p[0], side * p[1], h * TOL]);
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let weights = Some(vec![1.0, w, w, 1.0]);
        let curve = NurbsCurve::new(knots, points.collect(), weights).unwrap();
        Curve::Nurbs(Arc::new(curve))
    };
    let read = |c: &Curve| {
        let mut r = AxialRange::new(Point3::ORIGIN, up(), TOL).unwrap();
        r.add(c, ivl(0.0, 1.0)).unwrap();
        // one height is no range to `extent`, and both are met at one
        assert_eq!(r.clone().extent(), None);
        let out = outward(r).unwrap();
        for i in 0..=64 {
            let h = c.point(f64::from(i) / 64.0).z;
            assert!(out[0] <= h && h <= out[1], "{out:?} {h}");
        }
        out
    };
    let low = quarter(1.0, [0.0, 0.9, 0.9, 0.0]);
    let high = quarter(-1.0, [1.2, 0.3, 0.3, 1.2]);
    let middle = [&low, &high].map(|c| c.point(0.5).z / TOL);
    assert!((middle[0] - 0.636_396_103_1).abs() < 1e-9, "{middle:?}");
    assert!((middle[1] - 0.563_603_896_9).abs() < 1e-9, "{middle:?}");
    assert!(read(&low)[1] > read(&high)[0]);
}

/// Each halving of a span is charged and stopped at.
#[test]
fn an_outward_range_is_charged_and_stopped() {
    let points = vec![[1.0, 0.0, 0.0], [1.0, 0.0, 3.0], [1.0, 0.0, 1.0]];
    let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let arch = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let mut r = AxialRange::new(Point3::ORIGIN, up(), 1e-9).unwrap();
    r.add(&arch, ivl(0.0, 1.0)).unwrap();
    let (mut spent, stop) = (Budget::unlimited(), Stop::new());
    let read = r.clone().outward(&mut spent, &stop).unwrap().unwrap();
    // 6 t (1 - t) + t^2 is most at t = 3/5
    assert!((read[1] - 1.8).abs() < 3e-9, "{read:?}");
    assert!(spent.used() > 1);
    let short = r.clone().outward(&mut Budget::new(spent.used() - 1), &stop);
    assert!(matches!(short, Err(CurveError::Exhausted(_))), "{short:?}");
    stop.set();
    let out = r.outward(&mut Budget::unlimited(), &stop);
    assert!(matches!(out, Err(CurveError::Stopped)), "{out:?}");
}
