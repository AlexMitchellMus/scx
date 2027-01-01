// Written for solidcorex. Apache-2.0.
//! Whether two strands of a bridge meet anywhere in space.
//!
//! On openings that are tilted two strands can meet at different parts of their ways, and in
//! different rows. So every straight piece of each strand is held against every piece of each
//! other one that comes near it. Two meet where they come as near as rounding leaves two lines
//! that cross: a millionth of the strands' distance on the opening where they are closer.
//!
//! Two strands may end in one point of an opening. Their pieces there may meet in it, but not
//! run on along each other. A strand given twice may run along itself.

use scx_algo::box_tree::BoxTree;
use scx_num::extent3d::Extent3d;
use scx_num::line::nearest_on_segment;
use scx_num::vector3d::Point3;

use super::{CROSSED, ROUNDING, through::Corner};
use crate::error::CageError;

/// A straight piece of the strand `strand`.
struct Piece {
    strand: usize,
    ends: [Corner; 2],
}

/// Whether any two of `strands` meet, each given by its corners from the first opening over the
/// rings to the second. Names from `rings` on are those of points on rings. `ask` hears of the work before it is done, and its error ends the search.
pub(super) fn meet_anywhere<E: From<CageError>>(
    strands: &[Vec<Corner>],
    rings: usize,
    mut ask: impl FnMut(usize) -> Result<(), E>,
) -> Result<bool, E> {
    let mut pieces = Vec::new();
    let mut boxes = Vec::new();
    let mut widest = 0.0_f64;
    for (strand, corners) in strands.iter().enumerate() {
        ask(corners.len())?;
        for (&from, &to) in corners.iter().zip(corners.iter().skip(1)) {
            let (low, high) = (Extent3d::from_point(from.1), Extent3d::from_point(to.1));
            // (every corner is finite, so every piece has a box)
            if let (Some(low), Some(high)) = (low, high) {
                boxes.push(low.union(high));
                pieces.push(Piece {
                    strand,
                    ends: [from, to],
                });
            }
        }
        // No two strands are farther apart on an opening than twice what is farthest out.
        for corner in corners {
            widest = widest.max(corner.1.to_vec().length());
        }
    }
    ask(boxes.len())?;
    let reach = (2.0 * CROSSED + ROUNDING) * widest;
    let near = BoxTree::new(&boxes).self_pairs_until(reach, || ask(1))?;
    for (a, b) in near {
        ask(1)?;
        let (Some(a), Some(b)) = (pieces.get(a), pieces.get(b)) else {
            continue;
        };
        let (Some(one), Some(other)) = (strands.get(a.strand), strands.get(b.strand)) else {
            continue;
        };
        if a.strand != b.strand && allowed(one, other).is_some_and(|near| a.meets(b, rings, near)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How near two strands may come to each other, or `None` where both their ends are the same.
fn allowed(one: &[Corner], other: &[Corner]) -> Option<f64> {
    let ends = [(one.first()?, other.first()?), (one.last()?, other.last()?)];
    let apart = ends
        .iter()
        .filter(|(a, b)| !same_end(a, b))
        .map(|(a, b)| a.1.distance(b.1))
        .min_by(f64::total_cmp)?;
    let farthest = ends
        .iter()
        .flat_map(|(a, b)| [a.1, b.1])
        .map(|p| p.to_vec().length())
        .fold(0.0, f64::max);
    Some(CROSSED * apart + ROUNDING * farthest)
}

/// Whether two ends are one point of the cage, or two that lie on each other.
fn same_end(a: &Corner, b: &Corner) -> bool {
    a.0 == b.0 || a.1 == b.1
}

impl Piece {
    fn meets(&self, other: &Self, rings: usize, near: f64) -> bool {
        let ([a, b], [c, d]) = (self.ends, other.ends);
        // A point of an opening that both strands have: the ends across from it must keep off the
        // other piece. No two strands have a point of a ring in common.
        for (at, to, from, past) in [(a, b, c, d), (a, b, d, c), (b, a, c, d), (b, a, d, c)] {
            if at.0 < rings && from.0 < rings && same_end(&at, &from) {
                return off(to.1, [from.1, past.1]) <= near || off(past.1, [at.1, to.1]) <= near;
            }
        }
        between([a.1, b.1], [c.1, d.1]) <= near
    }
}

/// How far `p` is from the segment.
fn off(p: Point3, [a, b]: [Point3; 2]) -> f64 {
    nearest_on_segment(p, a, b).0.distance(p)
}

/// How far two segments are from each other. They are nearest at an end of one, or where the
/// line square to both meets them inside.
fn between([a, b]: [Point3; 2], [c, d]: [Point3; 2]) -> f64 {
    let ends = [
        off(a, [c, d]),
        off(b, [c, d]),
        off(c, [a, b]),
        off(d, [a, b]),
    ];
    let nearest = ends.into_iter().fold(f64::INFINITY, f64::min);
    let (u, v, way) = (b - a, d - c, c - a);
    let square = u.cross(v);
    let size = square.dot(square);
    let (s, t) = (way.cross(v).dot(square), way.cross(u).dot(square));
    let inside = size > 0.0 && (0.0..=size).contains(&s) && (0.0..=size).contains(&t);
    if inside {
        nearest.min(way.dot(square).abs() / size.sqrt())
    } else {
        nearest
    }
}

#[cfg(test)]
mod tests;
