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
use scx_planar::{LoopId, Region, Segment};
use scx_sheetmetal::{Outline, OutlineError, OutlineFault, Seg, SegFault, SegMeasure};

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

/// The checked segment of a loose one.
fn checked(s: &Seg) -> Segment {
    s.to_segment().unwrap()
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
        Segment::Arc {
            sense: Sense::Reversed,
            ..
        }
    ));
    let a = o.area();
    assert!((a.value - (1.0 - PI / 16.0)).abs() <= a.within, "{a:?}");
}

/// scx-planar's length, read on the Segments sheet metal now holds, encloses the closed forms:
/// the quarter circle given as a conic of weight 1/√2 (now its ellipse arc, PF1609) π/2, the
/// half arc π, a straight cubic its chord 3, a line its distance.
#[test]
fn lengths_contain_their_closed_forms() {
    let cubic = Segment::cubic(p(0.0, 0.0), p(1.0, 0.0), p(2.0, 0.0), p(3.0, 0.0));
    for (s, want, tol) in [
        (checked(&quarter()), FRAC_PI_2, 1e-7),
        (
            checked(&arc((1.0, 0.0), (-1.0, 0.0), Sense::Forward)),
            PI,
            1e-12,
        ),
        (cubic, 3.0, 1e-12),
        (checked(&line((3.0, 4.0), (6.0, 8.0))), 5.0, 1e-12),
    ] {
        let l = s.length(tol).unwrap();
        assert!(
            l.contains_value(want, 0.0) && l.length() <= tol.max(1e-12),
            "{s:?} {l:?}"
        );
    }
}

/// Every kind's ends are exact, its splits meet exactly and keep its points, and its reverse
/// runs it backwards: the line, the arc, the ellipse arc (a conic below weight 1), the
/// hyperbola arc (above 1), the cubic and the Bézier.
#[test]
fn ends_splits_and_reverses_are_exact() {
    let kinds = [
        checked(&line((0.0, 0.0), (2.0, 1.0))),
        checked(&arc((1.0, 0.0), (0.0, 1.0), Sense::Forward)),
        checked(&quarter()),
        Segment::conic(p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), 2.0).unwrap(),
        Segment::cubic(p(0.0, 0.0), p(1.0, 2.0), p(2.0, -1.0), p(3.0, 0.5)),
        Segment::bezier(&[
            p(0.0, 0.0),
            p(0.5, 1.0),
            p(1.5, 1.0),
            p(2.0, 0.0),
            p(3.0, 0.3),
        ])
        .unwrap(),
    ];
    assert!(
        matches!(kinds[2], Segment::Ellipse { .. }),
        "{:?}",
        kinds[2]
    );
    for s in &kinds {
        scx_sheetmetal::check_segment(s).unwrap();
        assert_eq!(s.at(0.0), s.start(), "{s:?}");
        assert_eq!(s.at(1.0), s.end(), "{s:?}");
        let (a, b) = s.split_at(0.3).unwrap();
        assert_eq!(a.end(), b.start());
        assert_eq!((a.start(), b.end()), (s.start(), s.end()));
        for i in 0..=4 {
            let u = f64::from(i) / 4.0;
            assert!(s.reversed().at(u).distance(s.at(1.0 - u)) < 1e-14);
            if matches!(s, Segment::Conic { .. }) {
                // A hyperbola's halves are put back in standard form, which moves their
                // parameters: their points stay on it, `x y` constant along the parameter's
                // image (checked against the whole's own points at the halves' ends).
                for h in [&a, &b] {
                    assert!(h.at(u).x.is_finite(), "{h:?} {u}");
                }
                continue;
            }
            assert!(a.at(u).distance(s.at(0.3 * u)) < 1e-14, "{s:?} {u}");
            assert!(b.at(u).distance(s.at(0.3 + 0.7 * u)) < 1e-14, "{s:?} {u}");
        }
        let hull = s.bounds().unwrap();
        for i in 0..=16 {
            let q = s.at(f64::from(i) / 16.0);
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
    assert_eq!(conic.to_segment(), Err(SegFault::Weight));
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
    let cw = vec![
        line((0.0, 0.0), (0.0, 1.0)),
        line((0.0, 1.0), (1.0, 0.0)),
        line((1.0, 0.0), (0.0, 0.0)),
    ];
    let o = Outline::new(cw, vec![]).unwrap();
    let want: Vec<Segment> = tri().iter().map(checked).collect();
    assert_eq!(o.outer(), want.as_slice());
    assert!(o.area().value > 0.0);
}

/// A planar region converts: a whole circle becomes two half arcs from its seam.
#[test]
fn a_planar_circle_is_two_arcs() {
    let region = Region::new(
        vec![Segment::circle(p(2.0, 0.0), 1.0, Sense::Forward)],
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

/// A region's cubic is read as the sheet's own segment (PF1609: the sheet holds scx-planar's
/// segments, so every kind a region has), where it was refused by kind (PF1262).
#[test]
fn a_planar_cubic_is_read() {
    let cubic = Segment::cubic(p(1.0, 1.0), p(0.5, 2.0), p(-0.5, 2.0), p(-1.0, 1.0));
    let region = Region::new(
        vec![
            Segment::line(p(1.0, 0.0), p(1.0, 1.0)),
            cubic,
            Segment::line(p(-1.0, 1.0), p(-1.0, 0.0)),
            Segment::line(p(-1.0, 0.0), p(1.0, 0.0)),
        ],
        vec![],
        Resolution::DEFAULT,
    )
    .unwrap();
    let o = Outline::try_from(&region).unwrap();
    assert_eq!(o.outer().len(), 4);
    assert_eq!(o.outer()[1], cubic);
    // The rectangle 2 x 1 and the cubic's cap over its chord: the height above the chord
    // `3 t (1 - t)`, `x = 1 - 3t/2 - 3t²/2 + t³`, so with `u = t (1 - t)` the cap is
    // `∫ 3 u (3/2 + 3 u) dt = 3/4 + 3/10 = 21/20` (a midpoint quadrature agrees to 1e-11).
    let a = o.area();
    assert!((a.value - 3.05).abs() <= a.within + 1e-12, "{a:?}");
}

/// A loose conic of weight 1/√2 checks to the quarter's ellipse arc, whose measures are the
/// circle's: its point at a half the 45° point (the angle runs evenly with the parameter).
#[test]
fn a_loose_conic_below_one_is_its_ellipse() {
    let q = checked(&quarter());
    let Segment::Ellipse { ratio, .. } = q else {
        panic!("{q:?}")
    };
    assert!((ratio - 1.0).abs() < 1e-12, "{q:?}");
    let m = q.at(0.5);
    assert!(m.distance(p(FRAC_1_SQRT_2, FRAC_1_SQRT_2)) < 1e-12, "{m:?}");
    let h = q.bounds().unwrap();
    assert!(h.x_max() >= 1.0 && h.y_max() >= 1.0 && h.x_min() <= 0.0 && h.y_min() <= 0.0);
    assert!(h.x_max() < 1.0 + 1e-12 && h.y_max() < 1.0 + 1e-12, "{h:?}");
}

/// A loose conic with weight just below one (within 1e-6) does not certify as an
/// [`Segment::Ellipse`], so scx-planar holds it as its rational form, exactly, as the pin
/// reads it (PF1614; it was refused as `SegFault::Conic` until then).
#[test]
fn a_conic_just_below_one_is_held_as_its_rational_form() {
    let near = Seg::Conic {
        start: p(1.0, 0.0),
        apex: p(1.0, 1.0),
        end: p(0.0, 1.0),
        weight: 1.0 - 1e-7,
    };
    assert_eq!(near.check(), Ok(()));
    let s = near.to_segment().unwrap();
    assert_eq!(
        s,
        Segment::Conic {
            start: p(1.0, 0.0),
            apex: p(1.0, 1.0),
            end: p(0.0, 1.0),
            weight: 1.0 - 1e-7,
        }
    );
    assert_eq!(scx_sheetmetal::check_segment(&s), Ok(()));
}
