// Written for solidcorex. Apache-2.0.
//! The nearest point of a NURBS curve over an interval whose ends lie a rounding off a knot
//! (TP-surface-b E3, pin #2656). The rail is a chain of straight cubic Bezier spans with triple
//! interior knots: the span an edge lies on, 26 mm long, and a span 4.8e-4 mm long on each side
//! of it. A straight cubic Bezier with evenly spaced control points is linear in its
//! parameter, so the closed form of every foot is known: the point's projection on the line
//! of the span, clamped to the interval.
//!
//! - a foot past an end of the interval, by a rounding or by 1e-4 mm, is the end;
//! - a foot inside is the projection;
//! - the same feet, with the interval reaching into the next span, are in that span.
//!
//! No number is read from the pin's results.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

const Z: f64 = 95.5;
/// The straight span's ends.
const A: [f64; 2] = [-126.37084495630205, -206.4726549577224];
const B: [f64; 2] = [-100.62831282965271, -202.4273999065569];
/// The tiny spans' far ends: past B and before A, on the same line.
const TAIL: [f64; 2] = [-100.62783340847137, -202.42732457050084];
const HEAD: [f64; 2] = [A[0] - (TAIL[0] - B[0]), A[1] - (TAIL[1] - B[1])];
/// The knots between the spans: the straight span is `KNOTS[1]..KNOTS[2]`.
const KNOTS: [f64; 4] = [
    0.5750590991300976,
    0.5750594477558282,
    0.5937789233610331,
    0.593779271986747,
];

fn rail() -> Curve {
    let lerp =
        |p: [f64; 2], q: [f64; 2], t: f64| [p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t];
    let mut pts: Vec<[f64; 3]> = Vec::new();
    for (p, q) in [(HEAD, A), (A, B), (B, TAIL)] {
        let from = usize::from(!pts.is_empty());
        pts.extend((from..4).map(|i| {
            let l = lerp(p, q, f64::from(i as u8) / 3.0);
            [l[0], l[1], Z]
        }));
    }
    let mut u = vec![KNOTS[0]; 4];
    for k in &KNOTS[1..3] {
        u.extend([*k; 3]);
    }
    u.extend([KNOTS[3]; 4]);
    let c = NurbsCurve::<3>::new(KnotVector::new(3, u).unwrap(), pts, None).unwrap();
    Curve::Nurbs(Arc::new(c))
}

fn len() -> f64 {
    (B[0] - A[0]).hypot(B[1] - A[1])
}

/// The point 1 mm from the line of the span, `s` along it from A: 1 mm to its side, 1 mm below.
fn beside(s: f64) -> Point3 {
    let (dx, dy) = (B[0] - A[0], B[1] - A[1]);
    let l = len();
    Point3::new(A[0] + (dx * s - dy) / l, A[1] + (dy * s + dx) / l, Z - 1.0)
}

/// The foot over `lo..hi`: its parameter and whether it is inside the interval.
fn closest(p: Point3, lo: f64, hi: f64) -> (f64, bool, f64) {
    let r = rail()
        .invert_within(
            p,
            Some(&Extent1d::new(lo, hi).unwrap()),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let inside = r.is_inside();
    let f = r.into_foot();
    (f.at, inside, f.distance)
}

/// The span's parameter at `s` mm from A.
fn param(s: f64) -> f64 {
    KNOTS[1] + (KNOTS[2] - KNOTS[1]) * s / len()
}

#[test]
fn a_foot_past_an_end_a_rounding_beyond_its_knot_is_the_end() {
    for past in [1e-9, 1e-6, 1e-4] {
        let (t, inside, d) = closest(beside(len() + past), KNOTS[1] + 2e-14, KNOTS[2] + 2e-14);
        assert!(inside, "{past}");
        // the nearest point of the interval is its end: the end of the span, to the sliver of
        // the next span the interval holds
        assert!((t - KNOTS[2]).abs() < 1e-9, "{past}: {t}");
        assert!((d - 2.0_f64.sqrt()).abs() < 1e-6, "{past}: distance {d}");
    }
}

#[test]
fn a_foot_before_a_start_a_rounding_before_its_knot_is_the_start() {
    for before in [1e-9, 1e-6, 1e-4] {
        let (t, inside, d) = closest(beside(-before), KNOTS[1] - 2e-14, KNOTS[2] - 2e-14);
        assert!(inside, "{before}");
        assert!((t - KNOTS[1]).abs() < 1e-9, "{before}: {t}");
        assert!((d - 2.0_f64.sqrt()).abs() < 1e-6, "{before}: distance {d}");
    }
}

#[test]
fn the_same_feet_are_the_end_when_the_interval_ends_on_the_knot() {
    let (t, inside, _) = closest(beside(len() + 1e-4), KNOTS[1], KNOTS[2]);
    assert!(inside);
    assert!((t - KNOTS[2]).abs() < 1e-12, "{t}");
}

#[test]
fn a_foot_inside_the_interval_is_the_projection() {
    for s in [0.25 * len(), 0.5 * len(), 0.9 * len()] {
        let (t, inside, d) = closest(beside(s), KNOTS[1] + 2e-14, KNOTS[2] + 2e-14);
        assert!(inside);
        assert!((t - param(s)).abs() < 1e-9, "{s}: {t} against {}", param(s));
        assert!((d - 2.0_f64.sqrt()).abs() < 1e-9, "{s}: distance {d}");
    }
}

#[test]
fn a_foot_in_the_next_span_is_there_when_the_interval_reaches_it() {
    // The tail span runs from B on along the same line, 4.8e-4 mm long: a foot 1e-4 past B
    // projects into it, at the fraction of its length.
    let tail = (TAIL[0] - B[0]).hypot(TAIL[1] - B[1]);
    let past = 1e-4;
    assert!(past < tail);
    let (t, inside, d) = closest(beside(len() + past), KNOTS[1], KNOTS[3]);
    assert!(inside);
    let want = KNOTS[2] + (KNOTS[3] - KNOTS[2]) * past / tail;
    assert!(t > KNOTS[2] && t < KNOTS[3], "{t}");
    // The distance is certified to a gap of 1e-12 of the size, so the place is fixed to about
    // its square root, a few 1e-6 mm: 1e-8 of the tail's parameter is 3e-5 mm of its 4.8e-4 mm.
    assert!((d - 2.0_f64.sqrt()).abs() < 1e-9, "distance {d}");
    assert!((t - want).abs() < 1e-8, "{t} against {want}");
}
