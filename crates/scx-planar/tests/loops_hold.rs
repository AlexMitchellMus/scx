// Written for solidcorex. Apache-2.0.
//! [`scx_planar::loops_hold`]: two edges exactly the resolution apart are apart, by the error of
//! that separation alone (row PF10293, issue #795).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::convert::Infallible;

use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{PlanarError, Segment, loops_hold, runs_along};

fn ring(at: [[f64; 2]; 4], turned: bool) -> Vec<Segment> {
    let at = at.map(|[x, y]| {
        if turned {
            Point2::new(y, x)
        } else {
            Point2::new(x, y)
        }
    });
    (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect()
}

fn held(outer: Vec<Segment>, hole: Vec<Segment>) -> Result<(), PlanarError> {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let error = |p: Point2, n: Vec2| 4.0 * f64::EPSILON * ((p.x * n.x).abs() + (p.y * n.y).abs());
    let done = loops_hold(vec![outer, hole], res, error, |_| Ok::<(), Infallible>(()));
    match done {
        Ok(v) => v,
        Err(never) => match never {},
    }
}

/// A hole `g` from an edge at 0, the far edge anywhere up to 2^29: the length of a wall along the
/// gap does not lend it any width, whichever axis it lies along.
#[test]
fn a_remote_edge_does_not_let_a_thin_wall_through() {
    for turned in [false, true] {
        for h in [10.0, 1e5, 1e8, f64::from(1 << 29)] {
            let outer = ring([[0.0, 0.0], [10.0, 0.0], [10.0, h], [0.0, h]], turned);
            for (g, stays) in [
                (4e-6, false),
                (6e-6, false),
                (9e-6, false),
                (9.999e-6, false),
                (9.999999999e-6, false),
                (1e-5, true),
                (1.1e-5, true),
            ] {
                let hole = ring([[2.0, g], [2.0, g + 3.0], [6.0, g + 3.0], [6.0, g]], turned);
                let got = held(outer.clone(), hole);
                if stays {
                    assert_eq!(got, Ok(()), "{turned} {h} {g}");
                } else {
                    let touch = matches!(got, Err(PlanarError::Touching { .. }));
                    assert!(touch, "{turned} {h} {g}: {got:?}");
                }
            }
        }
    }
}

/// Where the wall's own place is far out, its stored width is off by that place's rounding: at
/// 1000 a wall written as 1e-5 stays, one of 9.999e-6 does not.
#[test]
fn a_wall_far_out_is_read_by_its_own_place() {
    for turned in [false, true] {
        for (g, stays) in [(9.999e-6, false), (1e-5, true)] {
            let low = 1000.0;
            let outer = ring(
                [[0.0, low], [10.0, low], [10.0, 1010.0], [0.0, 1010.0]],
                turned,
            );
            let near = low + g;
            let hole = ring(
                [[2.0, near], [2.0, 1003.0], [6.0, 1003.0], [6.0, near]],
                turned,
            );
            assert_eq!(held(outer, hole).is_ok(), stays, "{turned} {g}");
        }
    }
}

/// Many holes, each exactly the resolution from the same edge: every pair is looked at again at
/// equality and stays, for work that grows with the holes; one of them thinner is found.
#[test]
fn many_walls_at_the_resolution_stay_for_linear_work() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let error = |p: Point2, n: Vec2| 4.0 * f64::EPSILON * ((p.x * n.x).abs() + (p.y * n.y).abs());
    let run = |n: u32, thin: Option<u32>| {
        let long = 8.0 * f64::from(n);
        let mut loops = vec![ring(
            [[0.0, 0.0], [long, 0.0], [long, 10.0], [0.0, 10.0]],
            false,
        )];
        for i in 0..n {
            let (x, g) = (
                8.0 * f64::from(i) + 2.0,
                if thin == Some(i) { 9e-6 } else { 1e-5 },
            );
            loops.push(ring(
                [[x, g], [x, 5.0], [x + 4.0, 5.0], [x + 4.0, g]],
                false,
            ));
        }
        let mut units = 0;
        let done = loops_hold(loops, res, error, |k| {
            units += k;
            Ok::<(), Infallible>(())
        });
        let held = match done {
            Ok(v) => v,
            Err(never) => match never {},
        };
        (held, units)
    };
    let mut units = Vec::new();
    for n in [64, 128, 256] {
        let (held, spent) = run(n, None);
        assert_eq!(held, Ok(()), "{n}");
        units.push(spent);
        let late = run(n, Some(n - 1)).0;
        assert!(
            matches!(late, Err(PlanarError::Touching { .. })),
            "{n}: {late:?}"
        );
    }
    assert!(units[1] * 10 < units[0] * 23, "{units:?}");
    assert!(units[2] * 10 < units[1] * 23, "{units:?}");
}

/// A strip is told by its stored places, one rounding short of the resolution as well as any narrower, and
/// only where the sides run beside each other: not end to end, and not where they part.
#[test]
fn a_strip_is_told_by_its_stored_places() {
    let r = 1e-5;
    let side =
        |x: [f64; 2], y: [f64; 2]| Segment::line(Point2::new(x[0], y[0]), Point2::new(x[1], y[1]));
    let a = side([0.0, 10.0], [0.0, 0.0]);
    for (b, strip) in [
        (side([10.0, 0.0], [9.999_999_999_621_423e-6; 2]), true),
        (side([12.0, 4.0], [4e-6; 2]), true),
        (side([10.0, 0.0], [1.000_001e-5; 2]), false),
        (side([10.0, 0.0], [4e-6, 1.0]), false),
        (side([10.0, 20.0], [0.0; 2]), false),
        (side([10.0, 10.0], [0.0, 5.0]), false),
    ] {
        assert_eq!(runs_along(&a, &b, r), strip, "{b:?}");
        assert_eq!(runs_along(&b, &a, r), strip, "{b:?}");
    }
}
