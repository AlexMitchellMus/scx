// Written for solidcorex. Apache-2.0.
//! The pass that finds the arcs of one wall is paid for before it starts, and stops inside.
#![allow(clippy::unwrap_used)]

use std::collections::BTreeSet;

use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;

use super::{Geo, Kept, Pair, RegionBooleanError, Vtx, one_wall};

/// A closed chain of `n` pieces.
fn chain(n: usize) -> Vec<Kept> {
    let vtx = |i: usize| Vtx {
        id: i % n,
        at: Point2::new((i % n) as f64, 0.0),
    };
    let piece = |i| Kept {
        from: vtx(i),
        to: vtx(i + 1),
        geo: Geo::Line,
        faces: Pair::default(),
        srcs: Vec::new(),
        curves: Vec::new(),
        chord: false,
    };
    (0..n).map(piece).collect()
}

#[test]
fn the_pass_costs_a_unit_a_piece_and_stops_inside() {
    for n in [10, 40] {
        let kept = chain(n);
        let run = |grant: u64, stop_at: usize| {
            let (stop, mut asked) = (Stop::new(), 0);
            let mut budget = Budget::new(grant);
            let made = one_wall(&kept, BTreeSet::new(), 1e-5, &mut budget, &mut || {
                asked += 1;
                if asked == stop_at {
                    stop.set();
                }
                stop.check().map_err(|_| RegionBooleanError::Stopped)
            });
            (made, asked, budget.used())
        };
        let all = n as u64;
        assert_eq!(run(all, n + 1), (Ok(BTreeSet::new()), n, all));
        assert_eq!(run(all, 3), (Err(RegionBooleanError::Stopped), 3, all));
        let (short, asked, _) = run(all - 1, n + 1);
        assert!(matches!(short, Err(RegionBooleanError::Exhausted(_))));
        assert_eq!(asked, 0);
    }
}
