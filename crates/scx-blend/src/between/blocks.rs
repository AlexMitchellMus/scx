// Written for solidcorex. Apache-2.0.
//! What bounds an edge reads it a few spans at a time: an enclosure walks every span of its
//! range, so one over a long spline is neither one unit of work nor one step between two looks
//! at the stop.

use scx_curve::{Curve, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use super::BetweenError;
use super::lid::Work;
use super::wall::{between, enclosed};
use crate::asked_rail::ivl_dot;

/// The most spans of a spline that are enclosed at once.
const SPANS: usize = 16;

/// The first `most` places at which a spline's spans part inside `lo` to `hi`, each once.
fn parts(curve: &Curve, [lo, hi]: [f64; 2], most: usize) -> impl Iterator<Item = f64> {
    let knots = match curve {
        Curve::Nurbs(n) => n.knots(),
        _ => &[],
    };
    let from = knots.partition_point(|&k| k <= lo);
    let mut last = lo;
    let inside = knots.iter().skip(from).copied();
    inside
        .take_while(move |&k| k < hi)
        .filter(move |&k| core::mem::replace(&mut last, k) < k)
        .take(most)
}

/// `over` of `curve` in ranges of at most [`SPANS`] spans, in order: a curve that is no spline,
/// or a short one, in one.
pub(super) fn blocks(curve: &Curve, [lo, hi]: [f64; 2]) -> impl Iterator<Item = [f64; 2]> {
    let mut rest = Some(lo);
    core::iter::from_fn(move || {
        let from = rest?;
        rest = parts(curve, [from, hi], SPANS).nth(SPANS - 1);
        Some([from, rest.unwrap_or(hi)])
    })
}

/// What an enclosure over a range within one of the [`blocks`] costs: that of every span in it.
pub(super) fn price(curve: &Curve, over: [f64; 2]) -> u64 {
    (parts(curve, over, SPANS).count() as u64 + 1) * enclosure_units(curve)
}

/// The points of `curve` over `[lo, hi]` least and farthest along `d`, as
/// [`Curve::ends_along_within`] finds them, a block at a time. A block whose box lies between
/// the points found before it is not searched.
pub(super) fn ends_along(
    curve: &Curve,
    [lo, hi]: [f64; 2],
    d: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point3; 2]>, BetweenError> {
    let search = |[a, b]: [f64; 2], budget: &mut Budget| {
        curve
            .ends_along_within(a, b, d, budget, stop)
            .map_err(BetweenError::curve)
    };
    let mut rest = blocks(curve, [lo, hi]).peekable();
    if rest.next_if(|&[_, b]| b >= hi).is_some() {
        return search([lo, hi], budget);
    }
    let start = curve.point(lo);
    let along = |p: Point3| (p - start).dot(d);
    let mut ends = [start; 2];
    let mut include = |[p, q]: [Point3; 2]| {
        if along(p) < along(ends[0]) {
            ends[0] = p;
        }
        if along(q) > along(ends[1]) {
            ends[1] = q;
        }
        ends.map(along)
    };
    let mut found = include([curve.point(hi); 2]);
    for [a, b] in rest {
        Work { budget, stop }.pay(price(curve, [a, b]))?;
        let held = curve.enclose_over(a, b);
        let from = between(start, Point3::new(0.0, 0.0, 0.0));
        let way = [held.x + from[0], held.y + from[1], held.z + from[2]];
        let reach: Ivl = ivl_dot(&way, &enclosed(d));
        if reach.lo >= found[0] && reach.hi <= found[1] {
            continue;
        }
        let Some(more) = search([a, b], budget)? else {
            return Ok(None);
        };
        found = include(more);
    }
    Ok(Some(ends))
}

#[cfg(test)]
pub(super) mod tests {
    #![allow(clippy::unwrap_used)]

    use core::f64::consts::TAU;
    use std::sync::Arc;

    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// The circle of `radius` about `centre`, from its point along `x` towards `y` over
    /// `[0, 2 pi]`, as a rational quadratic of `n` spans.
    pub(in crate::between) fn circle(
        centre: Point3,
        [x, y]: [Vec3; 2],
        radius: f64,
        n: u32,
    ) -> Curve {
        let half = TAU / f64::from(2 * n);
        let mut knots = vec![0.0; 3];
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for k in 0..=2 * n {
            let on = k % 2 == 0;
            let w = if on { 1.0 } else { fmath::cos(half) };
            let (s, c) = fmath::sin_cos(half * f64::from(k % (2 * n)));
            let p = centre + (x * c + y * s) * (radius / w);
            points.push([p.x, p.y, p.z]);
            weights.push(w);
            if on && 0 < k && k < 2 * n {
                knots.extend([half * f64::from(k); 2]);
            }
        }
        knots.extend([TAU; 3]);
        let knots = KnotVector::new(2, knots).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, points, Some(weights)).unwrap(),
        ))
    }

    /// The ranges follow each other over the whole and none has more than [`SPANS`] spans; a
    /// trim has only its own.
    #[test]
    fn the_blocks_of_a_range_are_its_spans() {
        for n in [3, 16, 17, 64, 10_000] {
            let c = circle(Point3::new(0.0, 0.0, 0.0), [Vec3::X, Vec3::Y], 1.0, n);
            let all: Vec<_> = blocks(&c, [0.0, TAU]).collect();
            assert_eq!(all.len(), n.div_ceil(16) as usize);
            assert!(all[0][0] == 0.0 && all[all.len() - 1][1] == TAU);
            assert!(all.windows(2).all(|w| w[0][1] == w[1][0]));
            let prices: Vec<u64> = all.iter().map(|&b| price(&c, b)).collect();
            assert!(prices.iter().all(|&p| p <= SPANS as u64));
            assert_eq!(prices.iter().sum::<u64>(), u64::from(n));
        }
        let c = circle(Point3::new(0.0, 0.0, 0.0), [Vec3::X, Vec3::Y], 1.0, 10_000);
        let span = TAU / 10_000.0;
        let trim = [5000.5 * span, 5002.5 * span];
        assert_eq!(blocks(&c, trim).collect::<Vec<_>>(), [trim]);
        assert_eq!(price(&c, trim), 3);
    }

    /// The farthest points of a circle in many spans are the circle's own, over the whole and a
    /// trim, and a grant for less than its spans ends the search.
    #[test]
    fn the_ends_of_a_long_curve_are_found_block_by_block() {
        let d = Vec3::new(0.6, 0.8, 0.0);
        let stop = Stop::new();
        for n in [64, 10_000] {
            let c = circle(Point3::new(3.0, -2.0, 5.0), [Vec3::X, Vec3::Y], 2.0, n);
            let top = fmath::atan2(0.8, 0.6);
            let along = |p: Point3| p.to_vec().dot(d) - 0.2;
            // it falls all the way over the last trim, from one end to the other
            let falls = [top + 0.5, 3.0];
            let [most, least] = falls.map(|t| along(c.point(t)));
            for (over, [least, most]) in [
                ([0.0, TAU], [-2.0, 2.0]),
                ([0.0, 1.5], [2.0 * fmath::cos(top), 2.0]),
                (falls, [least, most]),
            ] {
                let mut budget = Budget::unlimited();
                let ends = ends_along(&c, over, d, &mut budget, &stop)
                    .unwrap()
                    .unwrap();
                let got = ends.map(along);
                assert!((got[0] - least).abs() < 1e-9, "{n} {over:?} {got:?}");
                assert!((got[1] - most).abs() < 1e-9, "{n} {over:?} {got:?}");
            }
            let short = &mut Budget::new(u64::from(n) - 1);
            let e = ends_along(&c, [0.0, TAU], d, short, &stop).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted);
        }
    }
}
