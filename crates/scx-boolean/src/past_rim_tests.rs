// Written for solidcorex. Apache-2.0.
//! What names the crossing of a rim past which an edge runs on to a touch (row PF8744, review
//! 1380V): a continuous bound on the way, the touch on the way out of the span, and paid, stopped
//! reads.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
// small whole numbers, exact as floats
#![allow(clippy::cast_precision_loss)]

use std::sync::Arc;

use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;
use crate::contact::Member;

/// The coincidence distance.
const T: f64 = 1e-5;

/// The product of two polynomials, lowest power first.
fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    out
}

fn plus(a: &[f64], b: &[f64]) -> Vec<f64> {
    let at = |p: &[f64], k: usize| p.get(k).copied().unwrap_or(0.0);
    (0..a.len().max(b.len()))
        .map(|k| at(a, k) + at(b, k))
        .collect()
}

/// `T u^3 (1 - u)^2` in the place `s` of the piece `u = a + w s`.
fn foot(a: f64, w: f64) -> Vec<f64> {
    let (u, v) = ([a, w], [1.0 - a, -w]);
    times(&times(&times(&u, &u), &u), &times(&times(&v, &v), &[T]))
}

/// The foot along y over `u` in `[0, 1]`: at the height [`foot`], and where `bump`,
/// `4 T (1 - (16 u - 2)^2)^3` higher over `[1/16, 3/16]`, which joins it with two derivatives.
fn sheet(bump: bool) -> Surface {
    let cuts = [0.0, 0.0625, 0.1875, 1.0];
    let binomial =
        |n: usize, k: usize| (0..k).fold(1.0, |b, i| b * (n - i) as f64 / (i + 1) as f64);
    let mut section: Vec<[f64; 2]> = Vec::new();
    for (n, ab) in cuts.windows(2).enumerate() {
        let (a, w) = (ab[0], ab[1] - ab[0]);
        let mut h = foot(a, w);
        if bump && n == 1 {
            // over this piece 16 u - 2 is 2 s - 1
            let q = [0.0, 4.0, -4.0];
            h = plus(&h, &times(&times(&times(&q, &q), &q), &[4.0 * T]));
        }
        // as a Bezier curve of degree 6; the piece's first point is the last one's end
        for i in usize::from(n > 0)..=6 {
            let height = (0..=i.min(h.len() - 1))
                .map(|j| h[j] * binomial(i, j) / binomial(6, j))
                .sum();
            section.push([a + w * i as f64 / 6.0, height]);
        }
    }
    let knots = [vec![0.0; 7], vec![0.0625; 6], vec![0.1875; 6], vec![1.0; 7]];
    let points = [-1.0, 1.0]
        .iter()
        .flat_map(|y| section.iter().map(move |[x, z]| [*x, *y, *z]))
        .collect();
    let net = Net::new(2, section.len(), points).unwrap();
    let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let across = KnotVector::new(6, knots.concat()).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(along, across, net, None).unwrap(),
    ))
}

/// The seam: the x axis, run either way, with the parameters of the rim at x 0 and the touch at 1.
fn seams() -> [(Curve, [f64; 2]); 2] {
    let line = |a: f64, b: f64| {
        let at = |x| Point3::new(x, 0.0, 0.0);
        Curve::Line(scx_curve::Line::new(at(a), Vec3::new(b - a, 0.0, 0.0)).unwrap())
    };
    [(line(0.0, 1.0), [0.0, 1.0]), (line(1.0, 0.0), [1.0, 0.0])]
}

fn proved(
    seam: &(Curve, [f64; 2]),
    of: &Surface,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    runs_on(&seam.0, seam.1, of, T, budget, stop)
}

/// The bump stands 4 T off the seam between the rim and the quarter of the way, and the rim, the
/// quarters, the middle and the touch read the same with it and without. The bound tells them apart,
/// whichever way the seam runs.
#[test]
fn a_foot_that_leaves_the_seam_between_two_readings_is_no_way_on() {
    let (clear, bumped) = (sheet(false), sheet(true));
    for x in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let uv = Point2::new(0.5, x);
        let off = clear.point(uv).distance(bumped.point(uv));
        assert!(off < 1e-15, "at {x} the two are {off} apart");
    }
    let top = bumped.point(Point2::new(0.5, 0.125)).z;
    assert!(top > 3.99 * T && top < 4.01 * T, "{top}");
    for seam in seams() {
        let (mut b, stop) = (Budget::unlimited(), Stop::new());
        assert!(proved(&seam, &clear, &mut b, &stop).unwrap());
        assert!(!proved(&seam, &bumped, &mut b, &stop).unwrap());
    }
}

/// The search for the bound is paid for and stopped.
#[test]
fn the_way_to_the_touch_is_paid_for_and_stopped() {
    let clear = sheet(false);
    for seam in seams() {
        let mut spent = Budget::unlimited();
        assert!(proved(&seam, &clear, &mut spent, &Stop::new()).unwrap());
        assert!(spent.used() > 1);
        let ended = proved(&seam, &clear, &mut Budget::new(1), &Stop::new());
        assert!(
            matches!(ended, Err(BooleanError::Exhausted { .. })),
            "{ended:?}"
        );
        let stop = Stop::new();
        stop.set();
        let ended = proved(&seam, &clear, &mut Budget::unlimited(), &stop);
        assert!(matches!(ended, Err(BooleanError::Cancelled)), "{ended:?}");
    }
}

const SEAM: EdgeId = EdgeId::from_raw(3);
const WALL: FaceId = FaceId::from_raw(8);
const FOOT: FaceId = FaceId::from_raw(11);

fn span(side: Side, t: [f64; 2]) -> Span {
    Span {
        side,
        edge: SEAM,
        face: WALL,
        t: Extent1d::new(t[0], t[1]).unwrap(),
        ranged: false,
        read: T,
        stub: T,
        bridged: None,
    }
}

fn place(side: Side, edge: EdgeId, t: f64, on: On, tangent: bool) -> Contact {
    let member = |on| Member {
        on,
        point: Point3::new(t, 0.0, 0.0),
    };
    Contact::of(side, member(On::Edge { edge, t }), member(on), T, tangent)
}

fn on(face: FaceId) -> On {
    let uv = Point2::new(0.0, 0.0);
    On::Face { face, uv }
}

fn found(contacts: &[Contact], s: &Span, end: f64) -> Option<(f64, usize)> {
    let (mut scanned, mut budget) = (Scanned::default(), Budget::unlimited());
    Places::of(contacts, [s], &mut scanned, &mut budget, &Stop::new())
        .unwrap()
        .touch_past(contacts, s, end, FOOT)
}

/// The span ends at 0, and the foot is touched 0.02 past it: that touch is found, not one of the same
/// face 0.01 back inside the span, whichever way the edge runs and whichever operand it is of.
/// Without the touch past the end, the one inside is no way on.
#[test]
fn a_nearer_touch_back_inside_the_span_is_not_the_way_on() {
    for side in [Side::A, Side::B] {
        for (t, way) in [([-1.0, 0.0], 1.0), ([0.0, 1.0], -1.0)] {
            let s = span(side, t);
            let back = place(side, SEAM, -0.01 * way, on(FOOT), true);
            let past = place(side, SEAM, 0.02 * way, on(FOOT), true);
            assert_eq!(found(&[back, past], &s, 0.0), Some((0.02 * way, 1)));
            assert_eq!(found(&[past, back], &s, 0.0), Some((0.02 * way, 0)));
            assert_eq!(found(&[back], &s, 0.0), None);
        }
    }
}

/// The next place on the way out is the one that counts: a crossing of the foot, a touch of another
/// face or a third edge before the touch leaves the end unnamed.
#[test]
fn another_place_before_the_touch_ends_the_way() {
    let s = span(Side::B, [-1.0, 0.0]);
    let touch = place(Side::B, SEAM, 0.02, on(FOOT), true);
    let edge = EdgeId::from_raw(5);
    for (other, tangent) in [
        (on(FOOT), false),
        (on(FaceId::from_raw(2)), true),
        (On::Edge { edge, t: 0.5 }, false),
    ] {
        let before = place(Side::B, SEAM, 0.01, other, tangent);
        assert_eq!(found(&[touch, before], &s, 0.0), None);
        let after = place(Side::B, SEAM, 0.03, other, tangent);
        assert_eq!(found(&[after, touch], &s, 0.0), Some((0.02, 1)));
    }
}

/// The crossing named owes what the touch does, and keeps the debt of its own foot on the rim.
#[test]
fn the_crossing_owes_what_the_touch_owes() {
    let rim = EdgeId::from_raw(18);
    let mut touch = place(Side::B, SEAM, 0.02, on(FOOT), true);
    touch.sampled = [None, Some(SEAM)];
    let crossing = place(Side::B, SEAM, 0.0, On::Edge { edge: rim, t: 0.7 }, false);
    assert_eq!(crossing.resting_on(&touch).sampled, [None, Some(SEAM)]);
    let mut own = crossing;
    own.sampled = [Some(rim), None];
    assert_eq!(own.resting_on(&touch).sampled, [Some(rim), Some(SEAM)]);
}

/// Contacts of 6,400 other edges are read once, a unit for 64 of them and their sorts; a grant of ten ends the
/// read after 704 at most, and a stop set at the thousandth within the next 64.
#[test]
fn the_places_are_read_once_paid_and_stopped() {
    let many: Vec<Contact> = (0..6400)
        .map(|k| place(Side::A, EdgeId::from_raw(100 + k), 0.5, on(FOOT), true))
        .collect();
    let read = |budget: &mut Budget, stop: &Stop, at: usize| {
        let mut seen = 0_usize;
        let contacts = many.iter().inspect(|_| {
            seen += 1;
            if seen == at {
                stop.set();
            }
        });
        let made = Places::of(contacts, [], &mut Scanned::default(), budget, stop);
        (made.map(|_| ()), seen)
    };
    let mut budget = Budget::unlimited();
    let (made, seen) = read(&mut budget, &Stop::new(), 0);
    assert!(made.is_ok() && seen == 6400);
    assert!((100..=300).contains(&budget.used()), "{}", budget.used());
    let (made, seen) = read(&mut Budget::new(10), &Stop::new(), 0);
    assert!(
        matches!(made, Err(BooleanError::Exhausted { .. })),
        "{made:?}"
    );
    assert!(seen <= 704, "{seen}");
    let (made, seen) = read(&mut Budget::unlimited(), &Stop::new(), 1000);
    assert!(matches!(made, Err(BooleanError::Cancelled)), "{made:?}");
    assert!(seen <= 1064, "{seen}");
}

/// The spans of one edge on one face are asked in blocks, paid and stopped, down to the late miss.
#[test]
fn a_late_miss_among_the_spans_is_paid_for_and_stopped() {
    let spans: Vec<Span> = (0..6400)
        .map(|k| span(Side::A, [2.0 * f64::from(k), 2.0 * f64::from(k) + 1.0]))
        .collect();
    let places = Places::of(
        [],
        &spans,
        &mut Scanned::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let (curve, _) = &seams()[0];
    let t = 20_000.5;
    let ask = |budget: &mut Budget, stop: &Stop| {
        let at = (curve, t, curve.point(t));
        places.lies(
            (Side::A, SEAM, WALL),
            at,
            T,
            &mut Scanned::default(),
            budget,
            stop,
        )
    };
    let mut budget = Budget::unlimited();
    assert!(!ask(&mut budget, &Stop::new()).unwrap());
    assert_eq!(budget.used(), 100);
    let ended = ask(&mut Budget::new(99), &Stop::new());
    assert!(
        matches!(ended, Err(BooleanError::Exhausted { .. })),
        "{ended:?}"
    );
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        ask(&mut Budget::unlimited(), &stop),
        Err(BooleanError::Cancelled)
    ));
}
