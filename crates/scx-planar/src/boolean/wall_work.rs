// Written for solidcorex. Apache-2.0.
//! The pass that finds the arcs of one wall holds each of a run to the circle that is kept, is
//! paid for before it starts, and stops inside.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector2d::Point2;

use super::{
    Geo, Kept, Pair, RegionBooleanError, Touches, Vtx, dist, one_wall, ring, single_exits,
};
use crate::Segment;

const ZONE: f64 = 1e-5;

fn piece(from: Vtx, to: Vtx, geo: Geo) -> Kept {
    Kept {
        from,
        to,
        geo,
        faces: Pair::default(),
        srcs: Vec::new(),
        curves: Vec::new(),
        chord: false,
    }
}

/// A closed chain of `n` lines.
fn chain(n: usize) -> Vec<Kept> {
    let vtx = |i: usize| Vtx {
        id: i % n,
        at: Point2::new((i % n) as f64, 0.0),
    };
    (0..n)
        .map(|i| piece(vtx(i), vtx(i + 1), Geo::Line))
        .collect()
}

/// A round of 10 in `n` arcs whose centres go round a circle of radius `a`: each is close to the
/// next, and the ones across `2 a` apart. They meet where the neighbouring circles cross.
fn wandering(n: usize, a: f64) -> Vec<Kept> {
    let (r, h) = (10.0, PI / n as f64);
    let on = |at: f64, t: f64| Point2::new(at * fmath::cos(t), at * fmath::sin(t));
    let across = a * fmath::sin(h);
    let out = a * fmath::cos(h) + (r * r - across * across).sqrt();
    let vtx = |i: usize| Vtx {
        id: i % n,
        at: on(out, (2 * (i % n)) as f64 * h - h),
    };
    let geo = |i: usize| Geo::Arc {
        c: on(a, (2 * i) as f64 * h),
        r,
        ccw: true,
    };
    (0..n).map(|i| piece(vtx(i), vtx(i + 1), geo(i))).collect()
}

/// The segments the loop becomes, each with the most any vertex or arc it stands for is off its
/// circle; `held` is a vertex that stays.
fn walls(kept: &[Kept], start: usize, held: Option<usize>) -> Vec<f64> {
    let n = kept.len();
    let lp: Vec<&Kept> = (0..n).map(|i| &kept[(start + i) % n]).collect();
    let mut exits = single_exits(kept);
    if let Some(v) = held {
        exits.remove(&v);
    }
    let mut budget = Budget::unlimited();
    let loops = [lp];
    let exits = one_wall(&loops, exits, ZONE, &mut budget, &mut || Ok(())).unwrap();
    let made = ring(&loops[0], &exits, Touches::Decided, ZONE, &[]).unwrap();
    let near = |k: &Kept, c: Point2, r: f64| {
        let Geo::Arc { c: own, r: ro, .. } = k.geo else {
            panic!("an arc");
        };
        // the arc's middle on its own circle, and its ends
        let m = Point2::new(
            0.5 * (k.from.at.x + k.to.at.x) - own.x,
            0.5 * (k.from.at.y + k.to.at.y) - own.y,
        );
        let len = fmath::hypot(m.x, m.y);
        let mid = Point2::new(own.x + m.x / len * ro, own.y + m.y / len * ro);
        [k.from.at, mid, k.to.at]
            .iter()
            .map(|&p| (dist(c, p) - r).abs())
            .fold(0.0, f64::max)
    };
    made.segs
        .iter()
        .map(|s| match *s {
            Segment::Circle { centre, radius, .. } => kept
                .iter()
                .map(|k| near(k, centre, radius))
                .fold(0.0, f64::max),
            Segment::Arc {
                centre, start, end, ..
            } => {
                let r = 0.5 * (dist(centre, start) + dist(centre, end));
                let mut i = kept.iter().position(|k| k.from.at == start).unwrap();
                let mut most = near(&kept[i], centre, r);
                while kept[i].to.at != end {
                    i = (i + 1) % n;
                    most = most.max(near(&kept[i], centre, r));
                }
                most
            }
            _ => panic!("no arc: {s:?}"),
        })
        .collect()
}

/// Neighbours 3.9e-6 apart that end up 2e-5 apart are no one circle, wherever the loop starts,
/// closed or held at one vertex; nearly one circle, they are one.
#[test]
fn small_steps_from_arc_to_arc_do_not_add_up() {
    for start in 0..16 {
        for held in core::iter::once(None).chain((0..16).map(Some)) {
            let apart = walls(&wandering(16, 1e-5), start, held);
            assert!(apart.len() > 1, "{start} {held:?}: {apart:?}");
            for off in &apart {
                assert!(*off <= 0.5 * ZONE, "{start} {held:?}: {apart:?}");
            }
            let one = walls(&wandering(16, 1e-6), start, held);
            assert_eq!(one.len(), 1, "{start} {held:?}: {one:?}");
            assert!(one[0] <= 0.5 * ZONE, "{one:?}");
        }
    }
}

#[test]
fn the_pass_costs_a_unit_a_piece_and_stops_inside() {
    for n in [10, 40] {
        let kept = chain(n);
        let loops = [kept.iter().collect::<Vec<_>>()];
        let run = |grant: u64, stop_at: usize| {
            let (stop, mut asked) = (Stop::new(), 0);
            let mut budget = Budget::new(grant);
            let made = one_wall(&loops, BTreeSet::new(), ZONE, &mut budget, &mut || {
                asked += 1;
                if asked == stop_at {
                    stop.set();
                }
                stop.check().map_err(|_| RegionBooleanError::Stopped)
            });
            (made, asked, budget.used())
        };
        let all = n as u64;
        // once before anything, and at each piece of the two passes
        assert_eq!(run(all, 0), (Ok(BTreeSet::new()), 1 + 2 * n, all));
        assert_eq!(run(all, 1), (Err(RegionBooleanError::Stopped), 1, 0));
        for at in [3, n + 3] {
            assert_eq!(run(all, at), (Err(RegionBooleanError::Stopped), at, all));
        }
        let (short, asked, _) = run(all - 1, 0);
        assert!(matches!(short, Err(RegionBooleanError::Exhausted(_))));
        assert_eq!(asked, 1);
    }
}
