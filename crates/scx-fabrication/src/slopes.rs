// Written for solidcorex.
//! The sums of a slope of one set and a slope of another that can be the greatest along some
//! direction: how high two ends with many faces each rise together, without every pair of faces.

use core::cmp::Ordering;

use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;

/// A slope and its place in the plane the slopes lie in.
#[derive(Clone, Copy)]
struct Slope {
    at: Point2,
    is: Vec3,
}

/// Sums of one of `low` and one of `high`, all square to the unit axis `across` is square to:
/// whatever the direction, the greatest product of any such sum with it is among these. No more
/// than there are slopes, and one.
pub(crate) fn furthest_sums(low: &[Vec3], high: &[Vec3], across: [Vec3; 2]) -> Vec<Vec3> {
    let [low, high] = [low, high].map(|set| corners(set, across));
    // The corners of the sum of two convex polygons: their sides, taken in the order they turn.
    let mut sums = Vec::with_capacity(low.len() + high.len() + 1);
    let (mut ls, mut hs) = (sides(&low).peekable(), sides(&high).peekable());
    let (Some(mut l), Some(mut h)) = (low.first().copied(), high.first().copied()) else {
        return sums;
    };
    sums.push(l.is + h.is);
    loop {
        let of_low = match (ls.peek(), hs.peek()) {
            (None, None) => return sums,
            (Some(_), None) => true,
            (None, Some(_)) => false,
            (Some(a), Some(b)) => turns_first(*a, *b),
        };
        if let Some([_, to]) = if of_low { ls.next() } else { hs.next() } {
            if of_low {
                l = to;
            } else {
                h = to;
            }
            sums.push(l.is + h.is);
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
/// up in x, or straight up, are the first half of it.
fn turns_first(a: [Slope; 2], b: [Slope; 2]) -> bool {
    let [[ax, ay], [bx, by]] = [a, b].map(|[p, q]| [q.at.x - p.at.x, q.at.y - p.at.y]);
    let back = |x: f64, y: f64| x < 0.0 || (x == 0.0 && y < 0.0);
    match (back(ax, ay), back(bx, by)) {
        (false, true) => true,
        (true, false) => false,
        _ => ax * by - ay * bx >= 0.0,
    }
}

/// The corners of the convex polygon about `set`, counter-clockwise from the least in x, then y.
fn corners(set: &[Vec3], [x, y]: [Vec3; 2]) -> Vec<Slope> {
    let mut all: Vec<Slope> = set
        .iter()
        .map(|&is| Slope {
            at: Point2::new(is.dot(x), is.dot(y)),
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
    use super::*;
    use scx_num::fmath;

    /// The greatest product with a direction is that of all pairs, for fans, for slopes on a line,
    /// for one and for the same one many times over.
    #[test]
    fn the_furthest_sums_are_those_of_all_pairs() {
        let v = |x: f64, y: f64| Vec3::new(x, y, 0.0);
        let turned = |n: u32, from: f64, step: f64, r: f64| -> Vec<Vec3> {
            (0..n)
                .map(|i| {
                    let (s, c) = fmath::sin_cos(from + step * f64::from(i));
                    v(r * c, r * s)
                })
                .collect()
        };
        let line: Vec<Vec3> = (0..9)
            .map(|i| v(f64::from(i), 2.0 - f64::from(i)))
            .collect();
        let sets = [
            turned(40, 0.3, 0.1, 0.7),
            turned(7, 2.0, 2.4, 1.5),
            [turned(30, 0.0, 0.7, 0.2), turned(5, 1.0, 1.9, 3.0)].concat(),
            line,
            vec![v(0.4, -0.3)],
            vec![v(0.0, 0.0); 12],
            vec![v(-1.0, 0.5), v(1.0, 0.5)],
        ];
        let across = [v(0.6, 0.8), v(-0.8, 0.6)];
        for low in &sets {
            for high in &sets {
                let sums = furthest_sums(low, high, across);
                assert!(sums.len() <= low.len() + high.len() + 1);
                for i in 0..64 {
                    let (s, c) = fmath::sin_cos(0.1 * f64::from(i));
                    let most = |all: &mut dyn Iterator<Item = Vec3>| {
                        all.map(|g| g.dot(v(c, s)))
                            .fold(f64::NEG_INFINITY, f64::max)
                    };
                    let pairs =
                        most(&mut low.iter().flat_map(|l| high.iter().map(move |h| *l + *h)));
                    let got = most(&mut sums.iter().copied());
                    assert!((got - pairs).abs() < 1e-14, "{got} for {pairs}");
                }
            }
        }
        assert!(furthest_sums(&[], &sets[0], across).is_empty());
    }
}
