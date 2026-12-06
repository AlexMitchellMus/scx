// Written for solidcorex. Apache-2.0.
//! SH2: the 2-D segment kinds, their measures and the outline (research 78 Q10), judged against
//! closed forms: the unit circle's area π, the quarter circle's area π/4 and length π/2.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};

use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{LoopId, Region, Segment, SegmentKind};
use scx_sheetmetal::{Outline, OutlineError, OutlineFault, Seg, SegFault};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Seg {
    Seg::Line {
        start: p(a.0, a.1),
        end: p(b.0, b.1),
    }
}

fn arc(start: (f64, f64), end: (f64, f64), sense: Sense) -> Seg {
    Seg::Arc {
        centre: p(0.0, 0.0),
        start: p(start.0, start.1),
        end: p(end.0, end.1),
        sense,
    }
}

fn quarter() -> Seg {
    Seg::Conic {
        start: p(1.0, 0.0),
        apex: p(1.0, 1.0),
        end: p(0.0, 1.0),
        weight: FRAC_1_SQRT_2,
    }
}

/// The unit circle as two half arcs encloses π; the quarter circle with the two radii to it
/// encloses π/4; each within its proved bound, and the bound small.
#[test]
fn areas_contain_their_closed_forms() {
    let disc = Outline::new(
        vec![
            arc((1.0, 0.0), (-1.0, 0.0), Sense::Forward),
            arc((-1.0, 0.0), (1.0, 0.0), Sense::Forward),
        ],
        vec![],
    )
    .unwrap();
    let a = disc.area();
    assert!(
        (a.value - PI).abs() <= a.within && a.within < 1e-13,
        "{a:?}"
    );
    let wedge = Outline::new(
        vec![
            line((0.0, 0.0), (1.0, 0.0)),
            quarter(),
            line((0.0, 1.0), (0.0, 0.0)),
        ],
        vec![],
    )
    .unwrap();
    let a = wedge.area();
    assert!(
        (a.value - FRAC_PI_4).abs() <= a.within && a.within < 1e-13,
        "{a:?}"
    );
    // A hole takes its area off: the unit square with the disc of radius ¼ about its middle.
    let hole = vec![
        Seg::Arc {
            centre: p(0.5, 0.5),
            start: p(0.75, 0.5),
            end: p(0.25, 0.5),
            sense: Sense::Forward,
        },
        Seg::Arc {
            centre: p(0.5, 0.5),
            start: p(0.25, 0.5),
            end: p(0.75, 0.5),
            sense: Sense::Forward,
        },
    ];
    let square = vec![
        line((0.0, 0.0), (1.0, 0.0)),
        line((1.0, 0.0), (1.0, 1.0)),
        line((1.0, 1.0), (0.0, 1.0)),
        line((0.0, 1.0), (0.0, 0.0)),
    ];
    let o = Outline::new(square, vec![hole]).unwrap();
    assert!(matches!(
        o.holes()[0][0],
        Seg::Arc {
            sense: Sense::Reversed,
            ..
        }
    ));
    let a = o.area();
    assert!((a.value - (1.0 - PI / 16.0)).abs() <= a.within, "{a:?}");
}

/// Lengths enclose their closed forms: the quarter circle π/2, the half arc π, a straight cubic
/// its chord 3, a line its distance.
#[test]
fn lengths_contain_their_closed_forms() {
    // Chord and legs close as the square of the step: 1e-7 is reached in under 4096 pieces.
    let l = quarter().length(1e-7);
    assert!(
        (l.value - FRAC_PI_2).abs() <= l.within && l.within <= 1e-7,
        "{l:?}"
    );
    let l = arc((1.0, 0.0), (-1.0, 0.0), Sense::Forward).length(1e-12);
    assert!((l.value - PI).abs() <= l.within, "{l:?}");
    let cubic = Seg::Cubic {
        points: [p(0.0, 0.0), p(1.0, 0.0), p(2.0, 0.0), p(3.0, 0.0)],
    };
    let l = cubic.length(1e-12);
    assert!((l.value - 3.0).abs() <= l.within, "{l:?}");
    let l = line((3.0, 4.0), (6.0, 8.0)).length(1e-12);
    assert!((l.value - 5.0).abs() <= l.within, "{l:?}");
}

/// Every kind's ends are exact, its splits meet exactly and keep its points, and its reverse
/// runs it backwards.
#[test]
fn ends_splits_and_reverses_are_exact() {
    let kinds = [
        line((0.0, 0.0), (2.0, 1.0)),
        arc((1.0, 0.0), (0.0, 1.0), Sense::Forward),
        quarter(),
        Seg::Cubic {
            points: [p(0.0, 0.0), p(1.0, 2.0), p(2.0, -1.0), p(3.0, 0.5)],
        },
        Seg::Bezier {
            points: vec![
                p(0.0, 0.0),
                p(0.5, 1.0),
                p(1.5, 1.0),
                p(2.0, 0.0),
                p(3.0, 0.3),
            ],
        },
    ];
    for s in &kinds {
        s.check().unwrap();
        assert_eq!(s.point_at(0.0), s.start(), "{s:?}");
        assert_eq!(s.point_at(1.0), s.end(), "{s:?}");
        let (a, b) = s.split_at(0.3).unwrap();
        assert_eq!(a.end(), b.start());
        assert_eq!((a.start(), b.end()), (s.start(), s.end()));
        for i in 0..=4 {
            let u = f64::from(i) / 4.0;
            assert!(s.reversed().point_at(u).distance(s.point_at(1.0 - u)) < 1e-14);
            if matches!(s, Seg::Conic { .. }) {
                // A conic's halves are put back in standard form, which moves their
                // parameters: their points stay on the circle.
                for h in [&a, &b] {
                    let r = h.point_at(u).to_vec().length();
                    assert!((r - 1.0).abs() < 1e-14, "{h:?} {u}");
                }
                continue;
            }
            assert!(
                a.point_at(u).distance(s.point_at(0.3 * u)) < 1e-14,
                "{s:?} {u}"
            );
            assert!(
                b.point_at(u).distance(s.point_at(0.3 + 0.7 * u)) < 1e-14,
                "{s:?} {u}"
            );
        }
        let hull = s.hull().unwrap();
        for i in 0..=16 {
            let q = s.point_at(f64::from(i) / 16.0);
            let e = 1e-14;
            assert!(
                q.x >= hull.x_min() - e
                    && q.x <= hull.x_max() + e
                    && q.y >= hull.y_min() - e
                    && q.y <= hull.y_max() + e,
                "{s:?} {q:?}"
            );
        }
    }
}

/// What is no segment: a non-finite point, coincident ends, an arc whose ends are not on one
/// circle about its centre, a weight not above 0, a degree past the limit.
#[test]
fn what_is_no_segment_is_named() {
    assert_eq!(
        line((0.0, 0.0), (f64::NAN, 0.0)).check(),
        Err(SegFault::NotFinite)
    );
    assert_eq!(
        line((1.0, 1.0), (1.0, 1.0)).check(),
        Err(SegFault::Degenerate)
    );
    assert_eq!(
        arc((1.0, 0.0), (0.0, 1.1), Sense::Forward).check(),
        Err(SegFault::ArcRadius)
    );
    assert_eq!(
        arc((1.0, 0.0), (1.0, 0.0), Sense::Forward).check(),
        Err(SegFault::Degenerate)
    );
    let mut conic = quarter();
    if let Seg::Conic { weight, .. } = &mut conic {
        *weight = 0.0;
    }
    assert_eq!(conic.check(), Err(SegFault::Weight));
    let tall = Seg::Bezier {
        points: (0..12).map(|i| p(f64::from(i), 0.0)).collect(),
    };
    assert_eq!(tall.check(), Err(SegFault::Degree));
}

/// What is no outline: an empty loop, a loop that does not close, a segment that is none, a loop
/// there and back whose direction is undecided. A loop given the wrong way round is reversed.
#[test]
fn what_is_no_outline_is_named() {
    let err = |in_loop, at, fault| OutlineError { in_loop, at, fault };
    assert_eq!(
        Outline::new(vec![], vec![]),
        Err(err(LoopId::Outer, None, OutlineFault::Empty))
    );
    let open = vec![line((0.0, 0.0), (1.0, 0.0)), line((1.0, 0.0), (1.0, 1.0))];
    assert_eq!(
        Outline::new(open, vec![]),
        Err(err(LoopId::Outer, Some(0), OutlineFault::Open))
    );
    let back = vec![line((0.0, 0.0), (1.0, 0.0)), line((1.0, 0.0), (0.0, 0.0))];
    assert_eq!(
        Outline::new(back, vec![]),
        Err(err(LoopId::Outer, None, OutlineFault::Undecided))
    );
    let tri = || {
        vec![
            line((0.0, 0.0), (1.0, 0.0)),
            line((1.0, 0.0), (0.0, 1.0)),
            line((0.0, 1.0), (0.0, 0.0)),
        ]
    };
    let bad_hole = vec![line((0.1, 0.1), (0.1, 0.1))];
    assert_eq!(
        Outline::new(tri(), vec![bad_hole]),
        Err(err(
            LoopId::Hole(0),
            Some(0),
            OutlineFault::Seg(SegFault::Degenerate)
        ))
    );
    let cw: Vec<Seg> = tri().iter().rev().map(Seg::reversed).collect();
    let o = Outline::new(cw, vec![]).unwrap();
    assert_eq!(o.outer(), tri().as_slice());
    assert!(o.area().value > 0.0);
}

/// A planar region converts: a whole circle becomes two half arcs from its seam.
#[test]
fn a_planar_circle_is_two_arcs() {
    let region = Region::new(
        vec![Segment::Circle {
            centre: p(2.0, 0.0),
            radius: 1.0,
            sense: Sense::Forward,
        }],
        vec![],
        Resolution::DEFAULT,
    )
    .unwrap();
    let o = Outline::try_from(&region).unwrap();
    assert_eq!(o.outer().len(), 2);
    assert_eq!(o.outer()[0].start(), p(3.0, 0.0));
    assert_eq!(o.outer()[0].end(), p(1.0, 0.0));
    let a = o.area();
    assert!((a.value - PI).abs() <= a.within, "{a:?}");
}

/// A region with a segment the sheet does not read (a cubic) is refused naming the kind and its
/// place in the loop (PF1262), not dropped and then refused as open.
#[test]
fn a_planar_cubic_is_refused_by_kind() {
    let region = Region::new(
        vec![
            Segment::line(p(1.0, 0.0), p(1.0, 1.0)),
            Segment::cubic(p(1.0, 1.0), p(0.5, 2.0), p(-0.5, 2.0), p(-1.0, 1.0)),
            Segment::line(p(-1.0, 1.0), p(-1.0, 0.0)),
            Segment::line(p(-1.0, 0.0), p(1.0, 0.0)),
        ],
        vec![],
        Resolution::DEFAULT,
    )
    .unwrap();
    assert_eq!(
        Outline::try_from(&region),
        Err(OutlineError {
            in_loop: LoopId::Outer,
            at: Some(1),
            fault: OutlineFault::Kind(SegmentKind::Cubic),
        })
    );
}
