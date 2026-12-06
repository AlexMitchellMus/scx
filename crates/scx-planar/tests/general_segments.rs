// Written for solidcorex. Apache-2.0.
//! Ellipse arcs and cubic Béziers in a region (research 78, TA3b): areas against closed
//! forms and an independent quadrature, classification, the degenerate refusals, contacts,
//! the offset's refusal, and the walls' clearance certificate.

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    Clearance, Corner, Degenerate, Draft, OffsetError, Place, PlanarError, Region, Segment, Sense,
    offset_within, walls_apart,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res(r: f64) -> Resolution {
    Resolution::new(Length::from_mm(r)).unwrap_or(Resolution::DEFAULT)
}

/// The ellipse `a` by `b` about the origin as two half arcs split at the major vertices.
fn ellipse(a: f64, b: f64) -> Vec<Segment> {
    let m = Vec2::new(a, 0.0);
    let (e, w) = (p(a, 0.0), p(-a, 0.0));
    vec![
        Segment::ellipse(p(0.0, 0.0), m, b / a, [e, w], Sense::Forward),
        Segment::ellipse(p(0.0, 0.0), m, b / a, [w, e], Sense::Forward),
    ]
}

/// Line, quarter arc, line, cubic, line, line: smooth joints but at `(0, 4)` and `(0, 0)`.
fn mixed() -> Vec<Segment> {
    vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::arc(p(4.0, 1.0), p(4.0, 0.0), p(5.0, 1.0), Sense::Forward),
        Segment::line(p(5.0, 1.0), p(5.0, 2.0)),
        Segment::cubic(p(5.0, 2.0), p(5.0, 3.0), p(3.0, 4.0), p(2.0, 4.0)),
        Segment::line(p(2.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ]
}

fn bezier(q: [Point2; 4], s: f64) -> (Point2, Vec2) {
    let t = 1.0 - s;
    let w = [t * t * t, 3.0 * t * t * s, 3.0 * t * s * s, s * s * s];
    let dw = [
        -3.0 * t * t,
        3.0 * t * t - 6.0 * t * s,
        6.0 * t * s - 3.0 * s * s,
        3.0 * s * s,
    ];
    let pt = p(
        q.iter().zip(w).map(|(c, w)| c.x * w).sum(),
        q.iter().zip(w).map(|(c, w)| c.y * w).sum(),
    );
    let d = Vec2::new(
        q.iter().zip(dw).map(|(c, w)| c.x * w).sum(),
        q.iter().zip(dw).map(|(c, w)| c.y * w).sum(),
    );
    (pt, d)
}

#[test]
fn ellipse_region_has_the_ellipse_area() {
    let r = Region::new(ellipse(4.0, 2.0), vec![], res(1e-9)).unwrap();
    let want = PI * 4.0 * 2.0;
    assert!(
        (r.area() - want).abs() < 1e-12 * want,
        "{} vs {want}",
        r.area()
    );
    assert!(!r.outer_reversed());
    // Given clockwise, it is reversed and keeps its area.
    let cw: Vec<Segment> = ellipse(4.0, 2.0)
        .iter()
        .rev()
        .map(Segment::reversed)
        .collect();
    let r = Region::new(cw, vec![], res(1e-9)).unwrap();
    assert!(r.outer_reversed());
    assert!((r.area() - want).abs() < 1e-12 * want);
}

#[test]
fn ellipse_classifies_points_near_its_boundary() {
    let r = Region::new(ellipse(4.0, 2.0), vec![], res(1e-9)).unwrap();
    assert_eq!(r.classify(p(0.0, 1.999)).unwrap(), Place::Inside);
    assert_eq!(r.classify(p(0.0, 2.001)).unwrap(), Place::Outside);
    assert_eq!(r.classify(p(3.999, 0.0)).unwrap(), Place::Inside);
    assert_eq!(r.classify(p(-4.001, 0.0)).unwrap(), Place::Outside);
    // On the curve (x = 4 cos 1, y = 2 sin 1).
    let on = p(4.0 * fmath::cos(1.0), 2.0 * fmath::sin(1.0));
    assert_eq!(r.classify(on).unwrap(), Place::Boundary);
}

#[test]
fn mixed_region_area_matches_quadrature() {
    let r = Region::new(mixed(), vec![], res(1e-9)).unwrap();
    // Shoelace of the joints, the quarter circle's segment, and the cubic's bulge past its
    // chord by Simpson's rule on 2000 panels (an independent method).
    let v = [
        p(0.0, 0.0),
        p(4.0, 0.0),
        p(5.0, 1.0),
        p(5.0, 2.0),
        p(2.0, 4.0),
        p(0.0, 4.0),
    ];
    let mut area = 0.0;
    for (a, b) in v.iter().zip(v.iter().cycle().skip(1)) {
        area += 0.5 * (a.x * b.y - a.y * b.x);
    }
    area += 0.5 * (PI / 2.0 - 1.0);
    let q = [p(5.0, 2.0), p(5.0, 3.0), p(3.0, 4.0), p(2.0, 4.0)];
    let n = 2000;
    let f = |s: f64| {
        let (pt, d) = bezier(q, s);
        0.5 * (pt.x * d.y - pt.y * d.x)
    };
    let h = 1.0 / f64::from(n);
    let mut simpson = f(0.0) + f(1.0);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        simpson += w * f(f64::from(i) * h);
    }
    simpson *= h / 3.0;
    let chord = 0.5 * (q[0].x * q[3].y - q[0].y * q[3].x);
    area += simpson - chord;
    assert!((r.area() - area).abs() < 1e-11, "{} vs {area}", r.area());
    assert_eq!(r.classify(p(4.5, 2.5)).unwrap(), Place::Inside);
    assert_eq!(r.classify(p(4.9, 3.9)).unwrap(), Place::Outside);
}

#[test]
fn cubic_turning_a_half_turn_is_refused() {
    let outer = vec![
        Segment::cubic(p(0.0, 0.0), p(2.0, 0.0), p(2.0, 2.0), p(0.0, 2.0)),
        Segment::line(p(0.0, 2.0), p(0.0, 0.0)),
    ];
    let e = Region::new(outer, vec![], res(1e-9)).unwrap_err();
    assert!(
        matches!(
            e,
            PlanarError::Degenerate {
                why: Degenerate::Turns,
                ..
            }
        ),
        "{e}"
    );
    assert_eq!(e.name(), "Degenerate.Turns");
}

#[test]
fn ellipse_end_off_its_curve_is_refused() {
    let m = Vec2::new(4.0, 0.0);
    let outer = vec![
        Segment::ellipse(
            p(0.0, 0.0),
            m,
            0.5,
            [p(4.0, 0.0), p(-4.0, 0.0)],
            Sense::Forward,
        ),
        // Its parameter is pi/2's neighbour, but the point is 0.1 off the ellipse.
        Segment::ellipse(
            p(0.0, 0.0),
            m,
            0.5,
            [p(-4.0, 0.0), p(0.0, -2.1)],
            Sense::Forward,
        ),
        Segment::line(p(0.0, -2.1), p(4.0, 0.0)),
    ];
    let e = Region::new(outer, vec![], res(1e-9)).unwrap_err();
    assert_eq!(e.name(), "Degenerate.EndOffCircle", "{e}");
}

#[test]
fn hole_touching_the_ellipse_is_refused() {
    let c = p(3.0, 0.0);
    let hole = vec![
        Segment::arc(c, p(4.0, 0.0), p(2.0, 0.0), Sense::Forward),
        Segment::arc(c, p(2.0, 0.0), p(4.0, 0.0), Sense::Forward),
    ];
    let e = Region::new(ellipse(4.0, 2.0), vec![hole], res(1e-9)).unwrap_err();
    assert_eq!(e.name(), "Touching", "{e}");
    // Moved in by a tenth it is apart and inside.
    let c = p(2.9, 0.0);
    let hole = vec![
        Segment::arc(c, p(3.9, 0.0), p(1.9, 0.0), Sense::Forward),
        Segment::arc(c, p(1.9, 0.0), p(3.9, 0.0), Sense::Forward),
    ];
    let r = Region::new(ellipse(4.0, 2.0), vec![hole], res(1e-9)).unwrap();
    assert!((r.area() - (8.0 * PI - PI)).abs() < 1e-11);
}

#[test]
fn offset_refuses_a_general_region() {
    let r = Region::new(mixed(), vec![], res(1e-9)).unwrap();
    let o = offset_within(&r, Draft::new(0.1).unwrap(), Corner::Extend, 1.0);
    assert!(o.first_event().is_none());
    let e = o.section(0.5).unwrap_err();
    assert!(
        matches!(e, OffsetError::GeneralCurve { at } if at.segment == 3),
        "{e}"
    );
    assert!(o.joints_at(0.5).is_err());
}

/// Leaning out, the ellipse's moved halves separate, so they are proved apart far past its
/// width; a hole 0.1 from the ellipse, both moving toward each other, is apart for a reach
/// of 0.02 and not proved for 0.2 (they meet at 0.05).
#[test]
fn walls_apart_follows_the_lean() {
    let r = Region::new(ellipse(4.0, 2.0), vec![], res(1e-5)).unwrap();
    for (offset, reach) in [(0.9, 0.9), (-3.0, 3.0), (-10.0, 10.0)] {
        assert_eq!(walls_apart(&r, offset, reach), Clearance::Apart, "{offset}");
    }
    let c = p(2.9, 0.0);
    let hole = vec![
        Segment::arc(c, p(3.9, 0.0), p(1.9, 0.0), Sense::Forward),
        Segment::arc(c, p(1.9, 0.0), p(3.9, 0.0), Sense::Forward),
    ];
    let r = Region::new(ellipse(4.0, 2.0), vec![hole], res(1e-5)).unwrap();
    assert_eq!(walls_apart(&r, 0.02, 0.02), Clearance::Apart);
    assert!(matches!(
        walls_apart(&r, 0.2, 0.2),
        Clearance::Undecided { .. }
    ));
}

/// The general segments `Region::new` keeps, or reads as a line or arc (PF1126).
fn first(outer: Vec<Segment>) -> Option<Segment> {
    let r = Region::new(outer, vec![], res(1e-6)).ok()?;
    r.outer().segments().first().copied()
}

fn closed_by_lines(s: Segment) -> Vec<Segment> {
    let (a, b) = (s.start(), s.end());
    vec![
        s,
        Segment::line(b, p(b.x, 20.0)),
        Segment::line(p(b.x, 20.0), p(a.x, 20.0)),
        Segment::line(p(a.x, 20.0), a),
    ]
}

/// A cubic on its chord, running forward, is the line; one bowing ten resolutions off it,
/// or running back along it, stays the cubic.
#[test]
fn a_cubic_on_its_chord_is_read_as_the_line() {
    let a = p(0.0, 0.0);
    let b = p(30.0, 0.0);
    let on = Segment::cubic(a, p(10.0, 0.0), p(20.0, 0.0), b);
    assert_eq!(first(closed_by_lines(on)), Some(Segment::line(a, b)));
    // Within the resolution of the chord: still the line.
    let near = Segment::cubic(a, p(10.0, -4e-7), p(20.0, 4e-7), b);
    assert_eq!(first(closed_by_lines(near)), Some(Segment::line(a, b)));
    let bowed = Segment::cubic(a, p(10.0, -1e-5), p(20.0, -1e-5), b);
    assert_eq!(first(closed_by_lines(bowed)), Some(bowed));
    // Running back along its chord: no line (a region refuses it as folded on itself).
    let back = Segment::cubic(a, p(20.0, 0.0), p(10.0, 0.0), b);
    assert_eq!(back.exact_form(1e-6), back);
}

/// An ellipse arc of ratio one is the circular arc between its ends, the same way round;
/// one whose semi-axes differ by more than the resolution stays the ellipse arc.
#[test]
fn a_circular_ellipse_arc_is_read_as_the_arc() {
    let (c, a, b) = (p(5.0, 0.0), p(0.0, 0.0), p(10.0, 0.0));
    let circle = Segment::ellipse(c, Vec2::new(-5.0, 0.0), 1.0, [a, b], Sense::Reversed);
    assert_eq!(
        first(closed_by_lines(circle)),
        Some(Segment::arc(c, a, b, Sense::Reversed))
    );
    let oval = Segment::ellipse(c, Vec2::new(-5.0, 0.0), 0.999, [a, b], Sense::Reversed);
    assert_eq!(first(closed_by_lines(oval)), Some(oval));
}

/// `a` and `b` agree to `tol` relative to the larger of them and 1.
fn near(a: Vec2, b: Vec2, tol: f64) -> bool {
    (a - b).length() <= tol * a.length().max(b.length()).max(1.0)
}

/// `Segment::derivatives` (SolidCraft's `Seg2Geom::derivatives`, PF1591 B12): the closed forms
/// of a line, an arc and a cubic exactly; every kind's first derivative is `derivative_at`, and
/// each higher order is the central difference of the order below; past order 4 and at a NaN
/// parameter it refuses.
#[test]
fn derivatives_to_order_four_follow_each_kind_exactly() {
    use scx_planar::MAX_DERIVATIVE_ORDER;
    let line = Segment::line(p(1.0, 2.0), p(4.0, 6.0));
    let d = line.derivatives(0.3, 4).unwrap_or_default();
    assert_eq!(
        d,
        vec![Vec2::new(3.0, 4.0), Vec2::ZERO, Vec2::ZERO, Vec2::ZERO]
    );

    // the quarter of the unit circle from (1, 0) to (0, 1): (cos ps, sin ps), p = pi / 2
    let arc = Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), Sense::Forward);
    let (s, h) = (0.4, PI / 2.0);
    let (sn, cs) = fmath::sin_cos(h * s);
    let want = [
        Vec2::new(-sn, cs) * h,
        Vec2::new(-cs, -sn) * (h * h),
        Vec2::new(sn, -cs) * (h * h * h),
        Vec2::new(cs, sn) * (h * h * h * h),
    ];
    let got = arc.derivatives(s, 4).unwrap_or_default();
    assert_eq!(got.len(), 4);
    for (g, w) in got.iter().zip(want) {
        assert!(near(*g, w, 1e-14), "arc: {g:?} vs {w:?}");
    }

    let (q0, q1, q2, q3) = (p(0.0, 0.0), p(1.0, 3.0), p(4.0, -1.0), p(6.0, 2.0));
    let cubic = Segment::cubic(q0, q1, q2, q3);
    let third = ((q3 - q0) - (q2 - q1) * 3.0) * 6.0;
    let got = cubic.derivatives(0.7, 4).unwrap_or_default();
    assert!(near(got[2], third, 1e-14), "{:?} vs {third:?}", got[2]);
    assert_eq!(got[3], Vec2::ZERO);

    let bez = Segment::bezier(&[
        p(0.0, 0.0),
        p(1.0, 2.0),
        p(2.0, 3.0),
        p(4.0, 3.0),
        p(5.0, 1.0),
        p(6.0, 0.0),
    ]);
    let kinds = [
        Some(line),
        Some(arc),
        Some(cubic),
        Some(Segment::ellipse(
            p(1.0, -1.0),
            Vec2::new(3.0, 1.0),
            0.5,
            [p(4.0, 0.0), p(-2.0, -2.0)],
            Sense::Forward,
        )),
        Segment::hyperbola(p(0.0, 0.0), p(2.0, 2.0), p(4.0, 0.0), 2.5),
        bez,
    ];
    assert_eq!(kinds.iter().flatten().count(), 6, "every kind is built");
    let e = 1e-4;
    for seg in kinds.into_iter().flatten() {
        for s in [0.0, 0.35, 0.8] {
            let d = seg.derivatives(s, MAX_DERIVATIVE_ORDER).unwrap_or_default();
            assert_eq!(d.len(), MAX_DERIVATIVE_ORDER, "{seg:?}");
            assert!(near(d[0], seg.derivative_at(s), 1e-12), "{seg:?} at {s}");
            let lo = seg
                .derivatives(s - e, MAX_DERIVATIVE_ORDER)
                .unwrap_or_default();
            let hi = seg
                .derivatives(s + e, MAX_DERIVATIVE_ORDER)
                .unwrap_or_default();
            for j in 1..MAX_DERIVATIVE_ORDER {
                let diff = (hi[j - 1] - lo[j - 1]) / (2.0 * e);
                assert!(near(d[j], diff, 1e-5), "{seg:?} order {} at {s}", j + 1);
            }
        }
        assert_eq!(seg.derivatives(0.5, 2).map(|d| d.len()), Some(2));
        assert_eq!(seg.derivatives(0.5, 0), Some(vec![]));
        assert!(seg.derivatives(0.5, MAX_DERIVATIVE_ORDER + 1).is_none());
        assert!(seg.derivatives(f64::NAN, 1).is_none());
    }
}
