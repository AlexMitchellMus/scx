// Written for solidcorex. Apache-2.0.
//! What names the crossing of a rim past which an edge runs on to a touch (row PF8744, review
//! 1380V): a continuous bound on the way, the touch on the way out of the span, and paid, stopped
//! reads.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
// small whole numbers, exact as floats
#![allow(clippy::cast_precision_loss)]

use core::f64::consts::TAU;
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

/// The way on past `end` of `spans[0]`, of an edge along `curve` over `interval`.
fn found_on(
    (curve, interval): (&Curve, [f64; 2]),
    contacts: &[Contact],
    spans: &[Span],
    end: f64,
) -> Option<(f64, usize)> {
    let (mut scanned, mut budget) = (Scanned::default(), Budget::unlimited());
    let stop = Stop::new();
    let interval = Extent1d::new(interval[0], interval[1]).unwrap();
    Places::of(contacts, spans, &mut scanned, &mut budget, &stop)
        .unwrap()
        .touch_past(
            contacts,
            &spans[0],
            (curve, interval),
            end,
            FOOT,
            T,
            &mut scanned,
            &mut budget,
            &stop,
        )
        .unwrap()
}

fn found(contacts: &[Contact], s: &Span, end: f64) -> Option<(f64, usize)> {
    found_on((&seams()[0].0, [-5.0, 5.0]), contacts, &[*s], end)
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

/// The circle of radius 1 about the origin.
fn circle() -> Curve {
    use scx_num::frame::{Frame, Sense};
    let radius = scx_num::units::Length::from_mm(1.0);
    Curve::Circle(scx_curve::Circle::new(Frame::WORLD, radius, Sense::Forward).unwrap())
}

/// A circle from its vertex once round, the wall's span ending a quarter before the vertex and the foot
/// touched an eighth past it. The vertex stands between them, whether the span is read inside the edge's
/// interval or a turn off it. A span and touch with no vertex between are found, both ways round.
#[test]
fn no_way_on_passes_an_end_of_the_edge() {
    let circle = circle();
    let on_edge = |t: [f64; 2], touch: f64, end: f64| {
        let touch = place(Side::A, SEAM, touch, on(FOOT), true);
        found_on((&circle, [0.0, TAU]), &[touch], &[span(Side::A, t)], end)
    };
    assert_eq!(on_edge([-0.5, -0.25], 0.125, -0.25), None);
    assert_eq!(on_edge([TAU - 0.5, TAU - 0.25], 0.125, TAU - 0.25), None);
    assert_eq!(on_edge([0.25, 0.5], TAU - 0.125, 0.25), None);
    assert_eq!(on_edge([0.25, 0.5], 0.625, 0.5), Some((0.625, 0)));
    assert_eq!(on_edge([0.25, 0.5], 0.125, 0.25), Some((0.125, 0)));
    // a line's edge has an end between them too
    let touch = [place(Side::A, SEAM, 0.02, on(FOOT), true)];
    let s = [span(Side::A, [-1.0, 0.0])];
    let line = &seams()[0].0;
    assert_eq!(found_on((line, [-5.0, 0.01]), &touch, &s, 0.0), None);
}

/// Another face's place at the touch's parameter, or within the reach of it on either side, leaves the
/// end unnamed, in both orders of the records and both senses of the edge.
#[test]
fn a_touch_tied_with_another_place_is_no_way_on() {
    let other = on(FaceId::from_raw(2));
    for (t, way) in [([-1.0, 0.0], 1.0), ([0.0, 1.0], -1.0)] {
        let s = span(Side::A, t);
        let touch = place(Side::A, SEAM, 0.02 * way, on(FOOT), true);
        for (off, tangent) in [(0.0, true), (0.0, false), (0.5 * T, true), (-0.5 * T, true)] {
            let tied = place(Side::A, SEAM, (0.02 + off) * way, other, tangent);
            assert_eq!(found(&[touch, tied], &s, 0.0), None);
            assert_eq!(found(&[tied, touch], &s, 0.0), None);
        }
        let clear = place(Side::A, SEAM, (0.02 + 2.0 * T) * way, other, true);
        assert_eq!(found(&[clear, touch], &s, 0.0), Some((0.02 * way, 1)));
    }
}

/// A span of the edge on another face between the rim and the touch, its ends no contacts, leaves the
/// end unnamed, a sampled one too, and one read a turn away. One that ends at the rim, or starts at the
/// touch, does not.
#[test]
fn a_span_on_another_face_along_the_way_ends_it() {
    let line = &seams()[0].0;
    let third = FaceId::from_raw(2);
    for (t, way) in [([-1.0, 0.0], 1.0), ([0.0, 1.0], -1.0)] {
        let touch = [place(Side::A, SEAM, way, on(FOOT), true)];
        let ask = |between: [f64; 2], ranged: bool| {
            let mut ends = between.map(|x| x * way);
            ends.sort_by(f64::total_cmp);
            let other = Span {
                face: third,
                ranged,
                ..span(Side::A, ends)
            };
            let spans = [span(Side::A, t), other];
            found_on((line, [-5.0, 5.0]), &touch, &spans, 0.0)
        };
        for ranged in [false, true] {
            assert_eq!(ask([0.375, 0.625], ranged), None);
            assert_eq!(ask([-0.5, 0.25], ranged), None);
            assert_eq!(ask([0.5, 0.5 + 0.5 * T], ranged), None);
            assert_eq!(ask([-0.5, 0.0], ranged), Some((way, 0)));
            assert_eq!(ask([1.0, 2.0], ranged), Some((way, 0)));
        }
    }
    let circle = circle();
    let touch = [place(Side::A, SEAM, 2.0, on(FOOT), true)];
    for turn in [-TAU, 0.0, TAU] {
        let other = Span {
            face: third,
            ..span(Side::A, [1.25 + turn, 1.5 + turn])
        };
        let spans = [span(Side::A, [0.5, 1.0]), other];
        assert_eq!(found_on((&circle, [0.0, TAU]), &touch, &spans, 1.0), None);
    }
}

/// 2^40, where a double's step is 2.4e-4.
const FAR: f64 = 1_099_511_627_776.0;

/// The next place is the neighbour in the order of the parameters, however far the span's end is from it:
/// at 2^40 the distances from the end round to the same (review 1386V).
#[test]
fn the_next_place_is_told_far_from_zero() {
    let line = &seams()[0].0;
    for h in [1.0, FAR] {
        let touch = place(Side::A, SEAM, 0.0, on(FOOT), true);
        let wall = place(Side::A, SEAM, 5.0 * T, on(FaceId::from_raw(2)), false);
        let down = [span(Side::A, [h, h + 1.0])];
        let over = [-1.0, h + 2.0];
        for both in [[touch, wall], [wall, touch]] {
            assert_eq!(found_on((line, over), &both, &down, h), None, "{h}");
        }
        assert_eq!(
            found_on((line, over), &[touch], &down, h),
            Some((0.0, 0)),
            "{h}"
        );
    }
}

/// A third face's span is read by its two ends as they are stored: one that reaches 5e-5 into the way, or
/// a hair more than the reach, ends it wherever it starts (review 1386V).
#[test]
fn a_long_span_that_reaches_into_the_way_ends_it() {
    let line = &seams()[0].0;
    let touch = [place(Side::A, SEAM, 1.0, on(FOOT), true)];
    let ask = |third: [f64; 2]| {
        let third = Span {
            face: FaceId::from_raw(2),
            ..span(Side::A, third)
        };
        let spans = [span(Side::A, [-0.5, 0.0]), third];
        found_on((line, [third.t.min() - 1.0, 2.0]), &touch, &spans, 0.0)
    };
    for h in [1.0, 8.0, 1e3, FAR] {
        assert_eq!(ask([-h, 5.0 * T]), None, "{h}");
        assert_eq!(ask([-h, 1.000_000_000_01e-5]), None, "{h}");
        assert_eq!(ask([-h, 0.5 * T]), Some((1.0, 0)), "{h}");
    }
}

/// The same of a third span read turns away on a circle: told near zero, and where the turned ends are
/// known no better than the reach, declined.
#[test]
fn a_turned_span_that_reaches_into_the_way_ends_it() {
    let circle = circle();
    let touch = [place(Side::A, SEAM, 2.0, on(FOOT), true)];
    let ask = |third: [f64; 2], turns: f64| {
        let turn = turns * TAU;
        let third = Span {
            face: FaceId::from_raw(2),
            ..span(Side::A, third.map(|t| t + turn))
        };
        let spans = [span(Side::A, [0.5, 1.0]), third];
        found_on((&circle, [0.0, TAU]), &touch, &spans, 1.0)
    };
    for turns in [-1000.0, -2.0, -1.0, 0.0, 1.0, 3.0, 1000.0] {
        assert_eq!(ask([0.2, 1.0 + 1.001 * T], turns), None, "{turns}");
        assert_eq!(ask([2.0 - 1.001 * T, 3.0], turns), None, "{turns}");
        assert_eq!(ask([1.5, 1.5 + 0.1 * T], turns), None, "{turns}");
        assert_eq!(ask([0.2, 1.0 + 0.5 * T], turns), Some((2.0, 0)), "{turns}");
        assert_eq!(ask([2.0, 3.0], turns), Some((2.0, 0)), "{turns}");
    }
    for turns in [FAR, -FAR, FAR * FAR] {
        assert_eq!(ask([0.2, 1.0], turns), None, "{turns}");
    }
}

/// The curve from `a` to `b` over [0, 1] in `spans` equal spans of degree one.
fn dense(a: Point3, b: Point3, spans: usize) -> Curve {
    let at = |k: usize| k as f64 / spans as f64;
    let knots = std::iter::once(0.0)
        .chain((0..=spans).map(at))
        .chain([1.0])
        .collect();
    let points = (0..=spans)
        .map(|k| {
            let p = a + (b - a) * at(k);
            [p.x, p.y, p.z]
        })
        .collect();
    Curve::Nurbs(Arc::new(
        scx_nurbs::NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap(),
    ))
}

/// The derivative of a curve of 10,000 spans is read 64 spans at a time, 4 units each: a stop set at the
/// hundredth cell, or a grant of 40 units, ends the read there. The cells cover the range, end to end.
#[test]
fn a_dense_curve_is_read_in_paid_cells() {
    let curve = dense(
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        10_000,
    );
    let read = |budget: &mut Budget, at: usize| {
        let (stop, mut seen) = (Stop::new(), Vec::new());
        let of = cells(&curve, [0.1, 0.9]).inspect(|c| {
            seen.push(c.0);
            if seen.len() == at {
                stop.set();
            }
        });
        let d = slope(&curve, of, budget, &stop);
        (d, seen)
    };
    let mut budget = Budget::unlimited();
    let (d, seen) = read(&mut budget, 0);
    let d = d.unwrap().unwrap();
    assert!(d.x.lo > 0.999 && d.x.hi < 1.001 && d.y.mag() < 1e-9);
    assert!((125..=127).contains(&seen.len()), "{}", seen.len());
    assert_eq!(budget.used(), 4 * seen.len() as u64);
    assert!(seen[0][0] == 0.1 && seen[seen.len() - 1][1] == 0.9);
    assert!(seen.windows(2).all(|w| w[0][1] == w[1][0]));
    let (d, seen) = read(&mut Budget::new(40), 0);
    assert!(matches!(d, Err(BooleanError::Exhausted { .. })), "{d:?}");
    assert_eq!(seen.len(), 11);
    let (d, seen) = read(&mut Budget::unlimited(), 100);
    assert!(matches!(d, Err(BooleanError::Cancelled)), "{d:?}");
    assert_eq!(seen.len(), 100);
    // a curve with no knots is one cell, a repeated knot is passed, and no range has no cell
    assert_eq!(
        cells(&circle(), [0.0, 1.0]).collect::<Vec<_>>(),
        [([0.0, 1.0], 1)]
    );
    let twice = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let points = [0.0, 0.5, 1.0, 1.5, 2.0].map(|x| [x, 0.0, 0.0]).to_vec();
    let twice = Curve::Nurbs(Arc::new(
        scx_nurbs::NurbsCurve::new(twice, points, None).unwrap(),
    ));
    assert_eq!(cells(&twice, [0.0, 1.0]).last().unwrap().0[1], 1.0);
    assert_eq!(cells(&twice, [1.0, 1.0]).count(), 0);
}

/// Both proofs pay for the spans of a dense way and of a dense rim: the lookup before it reads the spans of
/// other faces, and the trim for the way and for the whole rim. A grant that is short of either ends it.
#[test]
fn a_dense_way_and_a_dense_rim_are_paid_for() {
    let n = 10_000;
    let o = Point3::new(0.0, 0.0, 0.0);
    let way = dense(o, Point3::new(1.0, 0.0, 0.0), n);
    let line = &seams()[0].0;
    let rim = dense(Point3::new(0.0, 1.5, 0.0), Point3::new(0.0, -1.5, 0.0), n);
    let ask = |face: &scx_brep::Brep, way: &Curve, budget: &mut Budget| {
        let ops = Operands { a: face, b: face };
        let rim = (face.edges().next().unwrap(), 0.5, o);
        let fc = face.faces().next().unwrap();
        stays_in(
            ops,
            (Side::A, fc),
            (way, [0.0, 1.0]),
            rim,
            [T, T],
            &mut Scanned::default(),
            budget,
            &Stop::new(),
        )
    };
    // 157 cells of 4 units
    let whole = 628;
    let plain = floor(1.5, false, None);
    let mut few = Budget::unlimited();
    assert!(ask(&plain, line, &mut few).unwrap());
    let mut b = Budget::unlimited();
    assert!(ask(&plain, &way, &mut b).unwrap());
    assert!(b.used() >= few.used() + whole - 1, "{}", b.used());
    let ended = ask(&plain, &way, &mut Budget::new(whole - 1));
    assert!(matches!(ended, Err(BooleanError::Exhausted { .. })));
    let dense_rim = floor(1.5, false, Some(rim));
    let mut b = Budget::unlimited();
    assert!(ask(&dense_rim, line, &mut b).unwrap());
    assert!(b.used() >= few.used() + whole - 1, "{}", b.used());
    let ended = ask(&dense_rim, line, &mut Budget::new(whole - 1));
    assert!(matches!(ended, Err(BooleanError::Exhausted { .. })));

    let touch = [place(Side::A, SEAM, 1.0, on(FOOT), true)];
    let spans = [span(Side::A, [0.0, 0.25])];
    let mut scanned = Scanned::default();
    let made = Places::of(
        &touch,
        &spans,
        &mut scanned,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let mut next = |budget: &mut Budget| {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        made.touch_past(
            &touch,
            &spans[0],
            (&way, over),
            0.25,
            FOOT,
            T,
            &mut scanned,
            budget,
            &Stop::new(),
        )
    };
    let mut b = Budget::unlimited();
    assert_eq!(next(&mut b).unwrap(), Some((1.0, 0)));
    assert!(b.used() >= 4 * 117, "{}", b.used());
    let ended = next(&mut Budget::new(100));
    assert!(matches!(ended, Err(BooleanError::Exhausted { .. })));
}

/// The straight edge from (0, 1.5, 0) to (0, -1.5, 0) over [0, 1] in `n` spans of degree one, their poles
/// evenly spaced and their weights 1 and 1.1 in turn.
fn weighted(n: usize) -> Curve {
    let at = |k: usize| k as f64 / n as f64;
    let knots = std::iter::once(0.0)
        .chain((0..=n).map(at))
        .chain([1.0])
        .collect();
    let points = (0..=n).map(|k| [0.0, 1.5 - 3.0 * at(k), 0.0]).collect();
    let weights = (0..=n)
        .map(|k| if k % 2 == 0 { 1.0 } else { 1.1 })
        .collect();
    let knots = KnotVector::new(1, knots).unwrap();
    Curve::Nurbs(Arc::new(
        scx_nurbs::NurbsCurve::new(knots, points, Some(weights)).unwrap(),
    ))
}

/// An edge of 10,000 spans is asked a cell at a time, a place near either end alike: a grant of one cell's
/// four units ends it at the next cell or half. Near the first end the tail is never read; near the last
/// one each cell before it is paid for. A short trim costs the same on a curve of any length
/// (review 1389L).
#[test]
fn a_box_that_comes_near_reads_no_more_than_is_paid_for() {
    for n in [128, 10_000] {
        let rim = weighted(n);
        let near = 1.5 - 1.5 / n as f64;
        let ball = 0.5 / n as f64;
        let face = floor(1.5, false, Some(rim.clone()));
        let ops = Operands { a: &face, b: &face };
        let fc = face.faces().next().unwrap();
        let ask = |y: f64, over: [f64; 2], budget: &mut Budget| {
            let p = Point3::new(0.0, y, 0.0);
            apart(p, &rim, over, ball, budget, &Stop::new())
        };
        for y in [near, -near] {
            let mut b = Budget::new(4);
            let ended = ask(y, [0.0, 1.0], &mut b);
            assert!(matches!(ended, Err(BooleanError::Exhausted { .. })), "{n}");
            assert_eq!(b.used(), 8, "{n} {y}");
            // the same through the face's outline
            let p = Point3::new(0.0, y, 0.0);
            let side = (Side::A, fc);
            let outline = |budget: &mut Budget| {
                let mut scanned = Scanned::default();
                rims_clear(
                    ops,
                    side,
                    None,
                    (p, ball),
                    &mut scanned,
                    budget,
                    &Stop::new(),
                )
            };
            assert!(!outline(&mut Budget::unlimited()).unwrap());
            assert!(matches!(
                outline(&mut Budget::new(4)),
                Err(BooleanError::Exhausted { .. })
            ));
        }
        // a cell is 64 spans: from the first, a halving each way at most
        let mut first = Budget::unlimited();
        assert!(!ask(near, [0.0, 1.0], &mut first).unwrap());
        assert!(first.used() <= 100, "{n}: {}", first.used());
        let mut last = Budget::unlimited();
        assert!(!ask(-near, [0.0, 1.0], &mut last).unwrap());
        let before = 4 * (n / 64 - 1) as u64;
        assert!(last.used() >= before && last.used() <= before + 100, "{n}");
        // a trim of a hundredth, clear of the place and not
        let trim = [0.5, 0.51];
        let mut short = Budget::unlimited();
        assert!(ask(near, trim, &mut short).unwrap());
        assert!(short.used() <= 12, "{n}: {}", short.used());
        assert!(!ask(1.5 - 3.0 * 0.505, trim, &mut Budget::unlimited()).unwrap());
        let stop = Stop::new();
        stop.set();
        let mut b = Budget::unlimited();
        let ended = apart(Point3::new(0.0, near, 0.0), &rim, trim, ball, &mut b, &stop);
        assert!(matches!(ended, Err(BooleanError::Cancelled)) && b.used() == 0);
    }
}

/// Clear and not clear by a hundredth of the distance, of a circle beside it and of a line that leans.
#[test]
fn a_curve_just_clear_is_told_from_one_that_is_not() {
    let leaning = Curve::Line(
        scx_curve::Line::new(Point3::new(-3.0, -4.0, 0.0), Vec3::new(6.0, 8.0, 0.0)).unwrap(),
    );
    for (curve, over, at) in [
        (circle(), [0.0, TAU], Point3::new(1.1, 0.0, 0.0)),
        (leaning, [0.0, 1.0], Point3::new(0.08, -0.06, 0.0)),
    ] {
        let ask = |within: f64| {
            let mut b = Budget::unlimited();
            let clear = apart(at, &curve, over, within, &mut b, &Stop::new()).unwrap();
            assert!(b.used() < 1000, "{}", b.used());
            clear
        };
        assert!(ask(0.099));
        assert!(!ask(0.101));
    }
}

/// The look for a contact that names the crossing ends at the first that does, and is paid for down to it.
/// Else it gives those at an end of the other edge, and no more.
#[test]
fn a_named_crossing_ends_the_look() {
    let rim = EdgeId::from_raw(18);
    let corner = scx_brep::VertexId::from_raw(4);
    let other = scx_brep::VertexId::from_raw(5);
    let names = place(Side::A, SEAM, 0.0, On::Edge { edge: rim, t: 0.7 }, false);
    let ends = place(Side::A, SEAM, 3.0, On::Vertex(corner), true);
    let far = place(Side::A, SEAM, 3.0, On::Vertex(other), true);
    let look = |all: &[Contact], budget: &mut Budget, at: usize| {
        let (stop, mut seen) = (Stop::new(), 0_usize);
        let all = all.iter().inspect(|_| {
            seen += 1;
            if seen == at {
                stop.set();
            }
        });
        let held = crate::contact::unnamed(
            (Side::A, SEAM, (Point3::new(0.0, 0.0, 0.0), T)),
            (rim, Some([corner, corner])),
            all,
            &mut Scanned::default(),
            budget,
            &stop,
        );
        (held.map(|h| h.map(|h| h.len())), seen)
    };
    let mut many = vec![far; 6400];
    many[10] = ends;
    let mut b = Budget::unlimited();
    let (held, seen) = look(&many, &mut b, 0);
    assert_eq!((held.unwrap(), seen, b.used()), (Some(1), 6400, 100));
    let (held, seen) = look(&many, &mut Budget::new(10), 0);
    assert!(matches!(held, Err(BooleanError::Exhausted { .. })));
    assert_eq!(seen, 704);
    let (held, seen) = look(&many, &mut Budget::unlimited(), 1000);
    assert!(matches!(held, Err(BooleanError::Cancelled)));
    assert!(seen <= 1064, "{seen}");
    many[20] = names;
    let mut b = Budget::unlimited();
    let (held, seen) = look(&many, &mut b, 0);
    assert_eq!((held.unwrap(), seen, b.used()), (None, 21, 0));
}

/// The face of z = 0 over x in [0, 2] and y in [-half, half], and where `window`, less 3/8 < x < 5/8,
/// |y| < 1/8. Its edge on x = 0 is first: straight, or `rim`, from y = half to -half.
fn floor(half: f64, window: bool, rim: Option<Curve>) -> scx_brep::Brep {
    use scx_brep::{Document, Draft, EdgeGeom, FaceRecord, RegionId, ShellRecord, VertexRecord};
    use scx_num::frame::{Frame, Sense};
    let doc = Document::default();
    let mut d = Draft::new();
    let mut ring = |corners: [(f64, f64); 4], first: Option<Curve>| {
        let at = corners.map(|(x, y)| Point3::new(x, y, 0.0));
        let v = at.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        let mut first = first;
        (0..4)
            .map(|i| {
                let j = (i + 1) % 4;
                let line = || Curve::Line(scx_curve::Line::new(at[i], at[j] - at[i]).unwrap());
                let shape = EdgeShape::Curve {
                    curve: first.take().unwrap_or_else(line),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let e = d.add_edge(EdgeGeom::new(shape, [v[i], v[j]])).unwrap();
                (e, Sense::Forward)
            })
            .collect::<Vec<_>>()
    };
    let mut rings = vec![ring(
        [(0.0, half), (0.0, -half), (2.0, -half), (2.0, half)],
        rim,
    )];
    if window {
        let (a, b, c) = (0.375, 0.625, 0.125);
        rings.push(ring([(a, -c), (a, c), (b, c), (b, -c)], None));
    }
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    let loops = d.exact_loops(&plane, &rings, &doc).unwrap();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    d.add_face(FaceRecord::new(plane, [outside, outside], loops))
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Whether the seam along the x axis over [0, 1], from the first edge of `face` at `t2`, is proved in it,
/// both ways round; the surface holds it all the way each time.
fn in_floor(
    face: &scx_brep::Brep,
    t2: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let ops = Operands { a: face, b: face };
    let fc = face.faces().next().unwrap();
    let g = face.edges().next().unwrap();
    let mut got = Vec::new();
    for (curve, way) in seams() {
        assert!(
            runs_on(
                &curve,
                way,
                fc.surface(),
                T,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .unwrap()
        );
        let rim = (g, t2, Point3::new(0.0, 0.0, 0.0));
        got.push(stays_in(
            ops,
            (Side::A, fc),
            (&curve, way),
            rim,
            [T, T],
            &mut Scanned::default(),
            budget,
            stop,
        )?);
    }
    assert_eq!(got[0], got[1]);
    Ok(got[0])
}

/// A window around the seam leaves the rim, the touch and the surface as they are. The edge leaves the
/// face at 3/8 and comes back at 5/8, so it is no way on; the uncut face is one.
#[test]
fn a_window_on_the_way_is_no_way_on() {
    let (mut b, stop) = (Budget::unlimited(), Stop::new());
    assert!(in_floor(&floor(1.5, false, None), 0.5, &mut b, &stop).unwrap());
    assert!(!in_floor(&floor(1.5, true, None), 0.5, &mut b, &stop).unwrap());
}

/// The rim itself comes back over the seam on the way, twice. A rim of the same kind that does not is no
/// hindrance.
#[test]
fn a_rim_that_comes_back_is_no_way_on() {
    let rim = |points: Vec<[f64; 3]>| {
        let n = points.len();
        let knots = KnotVector::new(n - 1, [vec![0.0; n], vec![1.0; n]].concat()).unwrap();
        Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
        ))
    };
    let back = rim(vec![
        [0.0, 1.5, 0.0],
        [0.0, -3.0, 0.0],
        [1.5, 3.0, 0.0],
        [0.0, -1.5, 0.0],
    ]);
    let y = |t: f64| back.point(t).y;
    let crossings: Vec<f64> = (0..1000)
        .map(|k| f64::from(k) / 1000.0)
        .filter(|t| (y(*t) < 0.0) != (y(*t + 1e-3) < 0.0))
        .collect();
    assert_eq!(crossings.len(), 3, "{crossings:?}");
    let t2 = crossings[0];
    let x = back.point(t2).x;
    assert!(crossings[1..].iter().all(|t| back.point(*t).x - x < 1.0));
    let (mut b, stop) = (Budget::unlimited(), Stop::new());
    // the seam is moved to the rim's first crossing, which the reach must hold
    let face = floor(1.5, false, Some(back));
    let ops = Operands { a: &face, b: &face };
    let at = Point3::new(x, 0.0, 0.0);
    let line = Curve::Line(scx_curve::Line::new(at, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let own = stays_in(
        ops,
        (Side::A, face.faces().next().unwrap()),
        (&line, [0.0, 1.0]),
        (face.edges().next().unwrap(), t2, at),
        [1e-2, 1e-2],
        &mut Scanned::default(),
        &mut b,
        &stop,
    );
    assert!(!own.unwrap());

    let flat = rim(vec![[0.0, 1.5, 0.0], [0.0, 0.0, 0.0], [0.0, -1.5, 0.0]]);
    assert!(in_floor(&floor(1.5, false, Some(flat)), 0.5, &mut b, &stop).unwrap());
}

/// The rim is a circle round once, its vertex and the way beside each other: on it, either side of it, and
/// away from it. The way goes out over the rim at each, and one a circle's width across comes back to it.
#[test]
fn a_way_beside_the_vertex_of_a_closed_rim_is_proved() {
    use scx_brep::{Document, Draft, EdgeGeom, FaceRecord, RegionId, ShellRecord, VertexRecord};
    use scx_num::frame::{Frame, Sense};
    let doc = Document::default();
    let mut d = Draft::new();
    let v = d
        .add_vertex(VertexRecord::new(circle().point(0.0)))
        .unwrap();
    let shape = EdgeShape::Curve {
        curve: circle(),
        interval: Extent1d::new(0.0, TAU).unwrap(),
    };
    let e = d.add_edge(EdgeGeom::new(shape, [v, v])).unwrap();
    let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    let loops = d
        .exact_loops(&plane, &[vec![(e, Sense::Forward)]], &doc)
        .unwrap();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    d.add_face(FaceRecord::new(plane, [outside, outside], loops))
        .unwrap();
    let disk = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let (ops, fc) = (
        Operands { a: &disk, b: &disk },
        disk.faces().next().unwrap(),
    );
    let g = disk.edges().next().unwrap();
    let ask = |t2: f64, long: f64| {
        let foot = circle().point(t2);
        let o = Point3::new(0.0, 0.0, 0.0);
        let way = Curve::Line(scx_curve::Line::new(foot, o - foot).unwrap());
        stays_in(
            ops,
            (Side::A, fc),
            (&way, [0.0, long]),
            (g, t2, foot),
            [T, T],
            &mut Scanned::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    for t2 in [0.0, 1e-3, 0.02, 1.0, TAU - 0.02, TAU - 1e-3, TAU] {
        assert!(ask(t2, 0.1), "at {t2}");
        assert!(!ask(t2, 2.0), "at {t2}");
        assert!(!ask(t2, 3.0 * T), "at {t2}");
    }
}

/// The proof of the trim is paid for and stopped: of a rim far longer than the way, the rest is searched.
#[test]
fn the_trim_is_paid_for_and_stopped() {
    let face = floor(6.0, false, None);
    let mut spent = Budget::unlimited();
    assert!(in_floor(&face, 0.5, &mut spent, &Stop::new()).unwrap());
    assert!(spent.used() > 1);
    let ended = in_floor(&face, 0.5, &mut Budget::new(1), &Stop::new());
    assert!(
        matches!(ended, Err(BooleanError::Exhausted { .. })),
        "{ended:?}"
    );
    let stop = Stop::new();
    stop.set();
    let ended = in_floor(&face, 0.5, &mut Budget::unlimited(), &stop);
    assert!(matches!(ended, Err(BooleanError::Cancelled)), "{ended:?}");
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
