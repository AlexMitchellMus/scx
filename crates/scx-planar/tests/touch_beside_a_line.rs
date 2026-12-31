// Written for solidcorex. Apache-2.0.
//! A hole's outline that touches the straight side of the outline it is cut from, at one point
//! part way along that side, as a hole through a bent sheet does in the sheet's flat where it
//! reaches the line the bend begins at (#1239). The outline is a circle, or a closed run of
//! cubics (the section of the hole on the bend, laid flat), and the touch lies at a joint of two
//! cubics or in the middle of one, whose chords all lie off the side there.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{
    Region, RegionBooleanError, RegionOp, RegionPiece, Segment, boolean_with_sources,
};

/// The side the holes touch: y = 5, from x = 0 to 60, turned by `turn` and moved by `by`.
#[derive(Clone, Copy)]
struct Placed {
    turn: f64,
    by: (f64, f64),
}

const PLACES: [Placed; 4] = [
    Placed {
        turn: 0.0,
        by: (0.0, 0.0),
    },
    Placed {
        turn: 0.6131,
        by: (3.0, -2.0),
    },
    Placed {
        turn: 0.0,
        by: (12_345.678, -9_876.54),
    },
    Placed {
        turn: 1.1,
        by: (1234.5, 4321.0),
    },
];

impl Placed {
    fn p(self, x: f64, y: f64) -> Point2 {
        let (s, c) = if self.turn == 0.0 {
            (0.0, 1.0)
        } else {
            fmath::sin_cos(self.turn)
        };
        Point2::new(c * x - s * y + self.by.0, s * x + c * y + self.by.1)
    }

    fn rect(self, y0: f64, y1: f64) -> Region {
        let q = [
            self.p(0.0, y0),
            self.p(60.0, y0),
            self.p(60.0, y1),
            self.p(0.0, y1),
        ];
        region(
            (0..4)
                .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
                .collect(),
        )
    }
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, Vec::new(), Resolution::DEFAULT).unwrap()
}

/// How a hole's outline is drawn.
#[derive(Debug, Clone, Copy)]
enum Drawn {
    /// One circle, seamed at this angle.
    Circle(f64),
    /// This many cubics on a circle, one joint at this angle.
    Cubics(usize, f64),
}

/// The hole of radius `r` about `(30, y)`.
fn hole(at: Placed, y: f64, r: f64, drawn: Drawn) -> Region {
    let on = |a: f64, k: f64, along: f64| {
        let (s, c) = fmath::sin_cos(a);
        at.p(30.0 + r * (c - k * along * s), y + r * (s + k * along * c))
    };
    region(match drawn {
        Drawn::Circle(seam) => {
            let start = on(seam, 0.0, 0.0);
            vec![Segment::circle_seamed_at(at.p(30.0, y), r, start, Sense::Forward).unwrap()]
        }
        Drawn::Cubics(n, first) => {
            let step = TAU / n as f64;
            let k = 4.0 / 3.0 * fmath::tan(step / 4.0);
            let joints: Vec<Point2> = (0..n)
                .map(|i| on(first + step * i as f64, 0.0, 0.0))
                .collect();
            (0..n)
                .map(|i| {
                    let a = first + step * i as f64;
                    Segment::cubic(
                        joints[i],
                        on(a, k, 1.0),
                        on(a + step, k, -1.0),
                        joints[(i + 1) % n],
                    )
                })
                .collect()
        }
    })
}

/// Outlines whose point at the angle `foot` lies at a joint, in the middle of a piece, or where a
/// circle is seamed or not.
fn outlines(foot: f64) -> [Drawn; 6] {
    [
        Drawn::Circle(0.0),
        Drawn::Circle(foot),
        Drawn::Cubics(16, foot),
        Drawn::Cubics(16, foot + PI / 16.0),
        Drawn::Cubics(4, foot),
        Drawn::Cubics(4, foot + PI / 4.0),
    ]
}

fn run(a: &Region, b: &Region, op: RegionOp) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    boolean_with_sources(
        &[a],
        &[b],
        op,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn area(pieces: &[RegionPiece]) -> f64 {
    pieces.iter().map(|p| p.region.area()).sum()
}

/// A hole inside the flat that touches its side: the flat with one hole, pinched at the touch,
/// for either side of the line, each outline and place. The side is 60 long, so a touch read the
/// resolution off moves at most 3e-4 of area.
#[test]
fn a_hole_touching_the_side_from_inside_is_one_hole_pinched_there() {
    for at in PLACES {
        for (r, side) in [(1.0, 1.0), (1.0, -1.0), (9.0, 1.0), (9.0, -1.0)] {
            let sheet = if side > 0.0 {
                at.rect(5.0, 30.0)
            } else {
                at.rect(-20.0, 5.0)
            };
            for drawn in outlines(-side * FRAC_PI_2) {
                for off in [0.0, 1e-9, -1e-9, 5e-6, -5e-6, 9e-6, -9e-6] {
                    let b = hole(at, 5.0 + side * (r + off), r, drawn);
                    let case = format!("r {r} side {side} {drawn:?} off {off:e}");
                    let got = run(&sheet, &b, RegionOp::Subtract).expect(&case);
                    assert_eq!(got.len(), 1, "{case}");
                    let one = &got[0].region;
                    assert_eq!(one.holes().len(), 1, "{case}");
                    assert_eq!(one.pinches().len(), 1, "{case}");
                    let on_side = at.p(30.0, 5.0);
                    assert!(one.pinches()[0].distance(on_side) < 1e-2, "{case}");
                    // The side runs to the contact and back: at most half its length times the
                    // offset, and nothing at an exact touch.
                    let most = 1e-6 + 31.0 * f64::abs(off);
                    assert!(
                        (area(&got) - (1500.0 - b.area())).abs() < most,
                        "{case}: {}",
                        area(&got)
                    );
                }
            }
        }
    }
}

/// The side drawn as two lines that meet where the hole touches it: the same hole, pinched there.
#[test]
fn a_hole_touching_a_joint_of_the_side_is_one_hole_pinched_there() {
    for at in PLACES {
        let q = [
            at.p(0.0, 5.0),
            at.p(30.0, 5.0),
            at.p(60.0, 5.0),
            at.p(60.0, 30.0),
            at.p(0.0, 30.0),
        ];
        let sheet = region(
            (0..5)
                .map(|i| Segment::line(q[i], q[(i + 1) % 5]))
                .collect(),
        );
        for drawn in outlines(-FRAC_PI_2) {
            let b = hole(at, 6.0, 1.0, drawn);
            let case = format!("moved by {:?} {drawn:?}", at.by);
            let got = run(&sheet, &b, RegionOp::Subtract).expect(&case);
            assert_eq!(got.len(), 1, "{case}");
            assert_eq!(got[0].region.holes().len(), 1, "{case}");
            assert_eq!(got[0].region.pinches().len(), 1, "{case}");
            assert!((area(&got) - (1500.0 - b.area())).abs() < 1e-6, "{case}");
        }
    }
}

/// The same holes with the sheet on the other side of the line: nothing is cut away, and the two
/// joined are the sheet and the hole's disc side by side; both orders of the operands.
#[test]
fn a_disc_touching_the_side_from_outside_takes_nothing_and_stays_apart() {
    for at in PLACES {
        for side in [1.0, -1.0] {
            let beyond = if side > 0.0 {
                at.rect(-20.0, 5.0)
            } else {
                at.rect(5.0, 30.0)
            };
            for drawn in outlines(-side * FRAC_PI_2) {
                let b = hole(at, 5.0 + side, 1.0, drawn);
                let case = format!("side {side} {drawn:?}");
                let whole = 1500.0;
                let left = run(&beyond, &b, RegionOp::Subtract).expect(&case);
                assert!((area(&left) - whole).abs() < 1e-6, "{case}");
                for (p, q) in [(&beyond, &b), (&b, &beyond)] {
                    let both = run(p, q, RegionOp::Union).expect(&case);
                    assert_eq!(both.len(), 2, "{case}");
                    assert!((area(&both) - whole - b.area()).abs() < 1e-6, "{case}");
                    let shared = run(p, q, RegionOp::Intersect).expect(&case);
                    assert!(shared.is_empty(), "{case}");
                }
            }
        }
    }
}

/// A hole that dips past the side by more than the resolution cuts it: the area the disc leaves,
/// by the circular segment past the line, however small the dip is beside the chords' sag.
#[test]
fn a_hole_dipping_past_the_side_opens_it() {
    for at in PLACES {
        let sheet = at.rect(5.0, 30.0);
        for first in [0.0, 0.5, 0.6, 1.0].map(|k| k * PI / 16.0 - FRAC_PI_2) {
            for dip in [1.1e-5, 1.5e-5, 2e-5, 5e-5, 1e-4, 1e-3] {
                let b = hole(at, 6.0 - dip, 1.0, Drawn::Cubics(16, first));
                let case = format!("moved by {:?} first {first} dip {dip:e}", at.by);
                let got = run(&sheet, &b, RegionOp::Subtract).expect(&case);
                assert_eq!(got.len(), 1, "{case}");
                assert!(got[0].region.holes().is_empty(), "{case}");
                assert!(got[0].region.pinches().is_empty(), "{case}");
                let half = fmath::acos(1.0 - dip);
                let past = half - (1.0 - dip) * fmath::sin(half);
                assert!(
                    (area(&got) - (1500.0 - PI + past)).abs() < 2e-6,
                    "{case}: {}",
                    area(&got) - 1500.0 + PI - past
                );
            }
        }
    }
}

/// The work is paid for before it is done: the exact grant builds, one unit less runs out, a
/// raised stop ends it as a stop, and four times the pieces cost no more than some four times as
/// much for each of the two long lists.
#[test]
fn the_work_is_paid_and_stopped() {
    let at = PLACES[0];
    let sheet = at.rect(5.0, 30.0);
    let cost = |n: usize| {
        let b = hole(at, 14.0, 9.0, Drawn::Cubics(n, -FRAC_PI_2));
        let ask = |budget: &mut Budget, stop: &Stop| {
            boolean_with_sources(
                &[&sheet],
                &[&b],
                RegionOp::Subtract,
                Resolution::DEFAULT,
                budget,
                stop,
            )
        };
        let mut all = Budget::unlimited();
        let done = ask(&mut all, &Stop::new()).unwrap();
        assert_eq!(done.len(), 1);
        let used = all.used();
        assert!(ask(&mut Budget::new(used), &Stop::new()).is_ok());
        assert!(matches!(
            ask(&mut Budget::new(used - 1), &Stop::new()),
            Err(RegionBooleanError::Exhausted(_))
        ));
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            ask(&mut Budget::unlimited(), &stop),
            Err(RegionBooleanError::Stopped)
        ));
        used
    };
    let (few, many) = (cost(16), cost(64));
    assert!(many <= 5 * few, "{few} {many}");
}
