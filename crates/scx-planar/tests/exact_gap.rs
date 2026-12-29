// Written for solidcorex. Apache-2.0.
//! A hole whose corner is exactly the resolution from the outer loop is apart from it, whichever way
//! the last digits fell; one nearer touches it (row `PF11531`).
#![allow(clippy::unwrap_used)]

use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{PlanarError, Segment, bounds_region};

const ZONE: f64 = 1e-5;

fn ring(corners: [[f64; 2]; 4]) -> Vec<Segment> {
    let [a, b, c, d] = corners.map(|[x, y]| Point2::new(x, y));
    vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::line(c, d),
        Segment::line(d, a),
    ]
}

/// A square with a hole `gap` over its lower side: at one corner, or, `level`, along a side.
fn held(gap: f64, level: bool) -> Result<(), PlanarError> {
    let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
    let outer = ring([[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]);
    let up = if level { 0.0 } else { 1.0 };
    let hole = ring([[5.0, gap], [5.0, 8.0], [9.0, 8.0], [9.0, gap + up]]);
    bounds_region(outer, vec![hole], res)
}

#[test]
fn a_corner_the_resolution_off_a_side_stays_and_a_nearer_one_touches() {
    for gap in [
        ZONE,
        ZONE * (1.0 + 1e-10),
        ZONE * (1.0 - 1e-10),
        ZONE * (1.0 - 1e-6),
    ] {
        assert_eq!(held(gap, false), Ok(()), "{gap:e}");
    }
    for gap in [0.0, 0.5 * ZONE, 0.99 * ZONE] {
        let e = held(gap, false);
        assert!(
            matches!(e, Err(PlanarError::Touching { .. })),
            "{gap:e}: {e:?}"
        );
    }
}

/// A side the resolution off along its length has two corners there.
#[test]
fn a_side_the_resolution_off_a_side_touches() {
    let e = held(ZONE, true);
    assert!(matches!(e, Err(PlanarError::Touching { .. })), "{e:?}");
}
