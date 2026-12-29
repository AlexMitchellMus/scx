// Written for solidcorex.
//! The sums of a slope of one set and a slope of another that can be the greatest along some
//! direction: how high two ends with many faces each rise together, without every pair of faces.

use core::cmp::Ordering;

use scx_num::expansion::Expansion;
use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

/// A slope and its place in the plane the slopes lie in.
#[derive(Clone, Copy)]
struct Slope {
    at: Point2,
    is: Vec3,
}

/// The greatest `of` over the sums of a slope of `low` and one of `high`, all square to the unit
/// axis `across` is square to, where `of` is a sum's greatest product with some places of a fixed
/// set: that is greatest at a corner of the polygon of the sums, so no other sum is looked at.
/// Nothing if either set is empty.
///
/// `pay` is asked before the work, and what it refuses with ends it: for the slopes of each set
/// before they are sorted, which runs to its end, and for each sum before it is made. That is two
/// for a slope at most, and one.
pub(crate) fn greatest<E>(
    low: &[Vec3],
    high: &[Vec3],
    across: [Vec3; 2],
    mut pay: impl FnMut(usize) -> Result<(), E>,
    mut of: impl FnMut(Vec3) -> f64,
) -> Result<Option<f64>, E> {
    pay(low.len())?;
    let low = corners(low, across);
    pay(high.len())?;
    let high = corners(high, across);
    let (Some(mut l), Some(mut h)) = (low.first().copied(), high.first().copied()) else {
        return Ok(None);
    };
    pay(1)?;
    let mut most = of(l.is + h.is);
    // The corners of the sum of two convex polygons: their sides, taken in the order they turn.
    let (mut ls, mut hs) = (sides(&low).peekable(), sides(&high).peekable());
    loop {
        let of_low = match (ls.peek(), hs.peek()) {
            (None, None) => return Ok(Some(most)),
            (Some(_), None) => true,
            (None, Some(_)) => false,
            (Some(a), Some(b)) => turns_first(*a, *b),
        };
        pay(1)?;
        if let Some([_, to]) = if of_low { ls.next() } else { hs.next() } {
            if of_low {
                l = to;
            } else {
                h = to;
            }
            most = most.max(of(l.is + h.is));
        }
    }
}

/// The sides of a polygon, each from one corner to the next; none of a single point.
fn sides(corners: &[Slope]) -> impl Iterator<Item = [Slope; 2]> {
    let next = corners.iter().cycle().skip(1);
    let sides = if corners.len() > 1 { corners.len() } else { 0 };
    corners.iter().zip(next).map(|(a, b)| [*a, *b]).take(sides)
}

/// Whether side `a` comes no later than side `b` on the way round from straight down: those that go
/// up in x, or straight up, are the first half of it. Within a half the turn from one to the other
/// decides, by its exact sign: a rounded one can be nothing for sides that are nearly parallel.
fn turns_first(a: [Slope; 2], b: [Slope; 2]) -> bool {
    let along = |[p, q]: [Slope; 2]| [(q.at.x, p.at.x), (q.at.y, p.at.y)];
    let back = |[(qx, px), (qy, py)]: [(f64, f64); 2]| qx < px || (qx == px && qy < py);
    let (a, b) = (along(a), along(b));
    match (back(a), back(b)) {
        (false, true) => true,
        (true, false) => false,
        _ => {
            let [[ax, ay], [bx, by]] = [a, b].map(|v| v.map(|(q, p)| Expansion::difference(q, p)));
            ax.mul(&by).sub(&ay.mul(&bx)).sign() >= 0
        }
    }
}

/// The corners of the convex polygon about `set`, counter-clockwise from the least in x, then y.
fn corners(set: &[Vec3], [x, y]: [Vec3; 2]) -> Vec<Slope> {
    let mut all: Vec<Slope> = set
        .iter()
        .map(|&is| Slope {
            // a zero has no sign here: the sort would put one before the other
            at: Point2::new(is.dot(x) + 0.0, is.dot(y) + 0.0),
            is,
        })
        .collect();
    all.sort_by(|a, b| a.at.x.total_cmp(&b.at.x).then(a.at.y.total_cmp(&b.at.y)));
    all.dedup_by(|a, b| a.at == b.at);
    if all.len() < 3 {
        return all;
    }
    let mut around = half(all.iter().copied());
    let back = half(all.iter().rev().copied());
    around.extend(back);
    around
}

/// The corners on one side of the polygon, but for the last, of slopes in the order they lie.
fn half(slopes: impl Iterator<Item = Slope>) -> Vec<Slope> {
    let mut kept: Vec<Slope> = Vec::new();
    for s in slopes {
        while let [.., a, b] = kept.as_slice()
            && orient2d(a.at, b.at, s.at) != Ordering::Greater
        {
            kept.pop();
        }
        kept.push(s);
    }
    kept.pop();
    kept
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use core::convert::Infallible;
    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;

    fn v(x: f64, y: f64) -> Vec3 {
        Vec3::new(x, y, 0.0)
    }

    /// The greatest product with a direction over all pairs, and as it is found, with the sums made.
    fn both(low: &[Vec3], high: &[Vec3], across: [Vec3; 2], way: Vec3) -> (f64, f64, usize) {
        let pairs = low.iter().flat_map(|l| high.iter().map(move |h| *l + *h));
        let pairs = pairs.map(|g| g.dot(way)).fold(f64::NEG_INFINITY, f64::max);
        let mut sums = 0;
        let of = |g: Vec3| {
            sums += 1;
            g.dot(way)
        };
        let got = greatest(low, high, across, |_| Ok::<_, Infallible>(()), of);
        (pairs, got.unwrap().unwrap(), sums)
    }

    fn turned(n: u32, from: f64, step: f64, r: f64) -> Vec<Vec3> {
        let at = |i| fmath::sin_cos(from + step * f64::from(i));
        (0..n).map(at).map(|(s, c)| v(r * c, r * s)).collect()
    }

    /// The greatest product with a direction is that of all pairs, for fans, for slopes on a line,
    /// for one, for the same one many times over and for sides that are nearly parallel.
    #[test]
    fn the_greatest_of_the_sums_is_that_of_all_pairs() {
        let line = |lean: f64| -> Vec<Vec3> {
            (0..9)
                .map(|i| v(f64::from(i), 2.0 - lean * f64::from(i)))
                .collect()
        };
        let u = fmath::powi(2.0, -27);
        let sets = [
            turned(40, 0.3, 0.1, 0.7),
            turned(7, 2.0, 2.4, 1.5),
            [turned(30, 0.0, 0.7, 0.2), turned(5, 1.0, 1.9, 3.0)].concat(),
            line(1.0),
            line(1.0 + 4.0 * f64::EPSILON),
            vec![v(0.0, 0.0), v(1.0 + u, 1.0 + 2.0 * u), v(0.0, 1.0)],
            vec![v(0.0, 0.0), v(1.0 + 2.0 * u, 1.0 + 3.0 * u), v(0.0, 1.0)],
            vec![v(0.4, -0.3)],
            vec![v(0.0, 0.0); 12],
            vec![v(-1.0, 0.5), v(1.0, 0.5)],
        ];
        for across in [[v(0.6, 0.8), v(-0.8, 0.6)], [v(1.0, 0.0), v(0.0, 1.0)]] {
            for low in &sets {
                for high in &sets {
                    for i in 0..64 {
                        let (s, c) = fmath::sin_cos(0.1 * f64::from(i));
                        let (pairs, got, sums) = both(low, high, across, v(c, s));
                        assert!(sums <= low.len() + high.len() + 1);
                        assert!((got - pairs).abs() < 1e-14, "{got} for {pairs}");
                    }
                }
            }
        }
        let free = |_| Ok::<_, Infallible>(());
        let none = greatest(&[], &sets[0], [v(1.0, 0.0); 2], free, |_| 1.0);
        assert_eq!(none, Ok(None));
    }

    /// Slopes one above the other are sorted by their height, whatever the signs of their zeros and
    /// the order they come in.
    #[test]
    fn a_zero_of_either_sign_is_one_place() {
        let zeros = [0.0, -0.0];
        for signs in 0..8_usize {
            let x = |i: usize| if (signs >> i) & 1 == 0 { 0.0 } else { -0.0 };
            for [i, j, k] in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let rise = |n: usize| match n {
                    0 => -2.0,
                    1 => -3.0,
                    _ => 4.0,
                };
                for (zero, flat) in zeros.into_iter().flat_map(|z| [(z, false), (z, true)]) {
                    // upright, and lying: then the zeros are those of the height
                    let at = |n: usize| {
                        let (across, up) = if flat {
                            (rise(n), x(n))
                        } else {
                            (x(n), rise(n))
                        };
                        Vec3::new(across, up, 0.0)
                    };
                    let set = [at(i), at(j), at(k)];
                    let one = [Vec3::new(0.0, 0.0, 0.0)];
                    let across = [Vec3::new(1.0, 0.0, zero), Vec3::new(0.0, 1.0, zero)];
                    let along = if flat { v(1.0, 0.0) } else { v(0.0, 1.0) };
                    for (way, most) in [(-along, 3.0), (along, 4.0)] {
                        assert_eq!(both(&set, &one, across, way), (most, most, 3), "{set:?}");
                        assert_eq!(both(&one, &set, across, way), (most, most, 3), "{set:?}");
                    }
                }
            }
        }
    }

    /// Of two sides whose turn is nothing in doubles the one that comes first is taken first.
    #[test]
    fn nearly_parallel_sides_keep_their_order() {
        let u = fmath::powi(2.0, -27);
        let side = |x: f64, y: f64| {
            [v(0.0, 0.0), v(x, y)].map(|is| Slope {
                at: Point2::new(is.x, is.y),
                is,
            })
        };
        // the exact turn from the one to the other is -u^2
        let (late, soon) = ([1.0 + u, 1.0 + 2.0 * u], [1.0 + 2.0 * u, 1.0 + 3.0 * u]);
        assert_eq!(late[0] * soon[1] - late[1] * soon[0], 0.0);
        for k in [1.0, -1.0] {
            let [late, soon] = [late, soon].map(|[x, y]| side(k * x, k * y));
            assert!(turns_first(soon, late) && !turns_first(late, soon));
            assert!(turns_first(late, late));
        }
    }

    /// Each step is paid for before it is done: a grant for the reading of the slopes alone makes
    /// no sum, one that ends among the sums makes those it pays for, and so does a stop.
    #[test]
    fn the_sums_are_paid_for_one_by_one() {
        let (low, high) = (turned(40, 0.3, 0.1, 0.7), turned(7, 2.0, 2.4, 1.5));
        let across = [v(1.0, 0.0), v(0.0, 1.0)];
        // the sums made, what was spent, and whether it came to its end
        let go = |grant: u64, stop_at: usize| {
            let (mut budget, stop, mut sums) = (Budget::new(grant), Stop::new(), 0_usize);
            let pay = |n: usize| {
                stop.check().map_err(|_| "stopped")?;
                budget.charge(n as u64).map_err(|_| "out")
            };
            let of = |_| {
                sums += 1;
                if sums == stop_at {
                    stop.set();
                }
                0.0
            };
            let end = greatest(&low, &high, across, pay, of).map(|_| ());
            (sums, end)
        };
        let sets = low.len() + high.len();
        let (all, end) = go(u64::MAX, 0);
        assert_eq!(end, Ok(()));
        assert!((20..=sets + 1).contains(&all), "{all}");
        for (grant, sums) in [(0, 0), (40, 0), (46, 0), (47, 0), (48, 1), (57, 10)] {
            assert_eq!(go(grant, 0), (sums, Err("out")), "{grant}");
        }
        assert_eq!(go((sets + all) as u64, 0), (all, Ok(())));
        assert_eq!(go((sets + all - 1) as u64, 0), (all - 1, Err("out")));
        for at in [1, 10, all - 1] {
            assert_eq!(go(u64::MAX, at), (at, Err("stopped")));
        }
    }
}
