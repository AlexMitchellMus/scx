// Written for solidcorex. Apache-2.0.
//! Whether a closed path of lines lies in one plane, for the section swept round it.
//!
//! The runs of such a path cut at its corners' mitres and united are the four sides mitred only in a
//! plane: out of it, where a line's mitres meet inside the section, the cuts leave more of the line
//! than its mitres do. The answer decides a route, so it must not hang on the corner the path starts
//! at nor on the way round it is walked: the plane is that of the whole ring, and all is read from the
//! ring's own first corner on (the least by its coordinates).

use core::cmp::Ordering;

use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::bent;
use super::cornered::ends;
use crate::frames::{Path, Piece, Rotation};

/// What a path is to a section swept round it ([`plane_of`]).
pub(super) enum Ring {
    /// Not a closed path of lines.
    No,
    /// One in a plane.
    Flat(Flat),
    /// One in no plane.
    Folded,
}

/// The plane of a [`Ring`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Flat {
    /// Its unit normal, right-handed the way the ring is walked.
    pub(super) normal: UnitVec3,
    /// How far the farthest point of the section is carried off a plane parallel to it, the zone at
    /// most: nothing round a ring that lies in it exactly.
    pub(super) off: f64,
}

/// Whether `path` is a closed path of lines and, if it is, the plane it lies in.
///
/// It lies in one where its corners' heights over that plane (through the ring's area vector) differ
/// by the `zone` at most, and so do those of a point of the section `lever` from the path, carried
/// round the corners as the sweep carries it.
pub(super) fn plane_of(path: &Path, res: Resolution, lever: f64, zone: f64) -> Ring {
    let joints: Option<Vec<(Point3, Point3, bool)>> = path
        .joints()
        .map(|(p, _, c)| {
            let (from, to) = ends(p);
            matches!(p, Piece::Line { .. }).then_some((from, to, c.is_some()))
        })
        .collect();
    let Some(joints) = joints.filter(|_| path.is_closed(res)) else {
        return Ring::No;
    };
    // each corner halfway between the end of the one line and the start of the next, the same from
    // both sides; a joint within a line is none
    let before = joints.last().into_iter().chain(&joints);
    let corners: Vec<Point3> = before
        .zip(&joints)
        .enumerate()
        .filter(|(k, (_, at))| at.2 || (*k == 0 && !bent::closing_smooth(path)))
        .map(|(_, (before, at))| {
            let (p, q) = (before.1, at.0);
            Point3::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y), 0.5 * (p.z + q.z))
        })
        .collect();
    flat(&corners, lever, zone).map_or(Ring::Folded, Ring::Flat)
}

/// The plane the closed polygon `corners` lies in for a section reaching `lever`
/// ([`plane_of`]); `None` where it lies in none. The same from every corner, and the opposite for the
/// polygon walked the other way.
fn flat(corners: &[Point3], lever: f64, zone: f64) -> Option<Flat> {
    if corners.len() < 3 {
        return None;
    }
    let there = least_first(corners.to_vec());
    let back = least_first(corners.iter().rev().copied().collect());
    let turned = order(&back, &there) == Ordering::Less;
    let ring = if turned { back } else { there };
    let flat = canonical(&ring, lever, zone)?;
    let normal = if turned { -flat.normal } else { flat.normal };
    Some(Flat { normal, ..flat })
}

/// [`flat`] of the corners in the ring's own order.
fn canonical(ring: &[Point3], lever: f64, zone: f64) -> Option<Flat> {
    let first = *ring.first()?;
    let sides = || ring.iter().zip(ring.iter().cycle().skip(1));
    let area = sides().fold(Vec3::ZERO, |sum, (&p, &q)| {
        sum + (p - first).cross(q - first)
    });
    let normal = area.normalized()?;
    let n = normal.as_vec();
    let heights = ring.iter().map(|p| (*p - first).dot(n));
    if width(heights) > zone {
        return None;
    }
    // the plane's normal as the section sees it on each line, and how far that wanders: what a
    // point `lever` from the path is carried off a plane parallel to the ring's
    let ways = sides()
        .map(|(&p, &q)| (q - p).normalized().map(UnitVec3::as_vec))
        .collect::<Option<Vec<_>>>()?;
    let mut carried = Rotation::IDENTITY;
    let mut seen = vec![n];
    for (from, to) in ways.iter().zip(ways.iter().skip(1)) {
        let turn = from.cross(*to);
        if let Some(axis) = turn.normalized() {
            let angle = fmath::atan2(turn.length(), from.dot(*to));
            carried = Rotation::about(axis, angle).after(&carried);
        }
        seen.push(carried.inverse().apply(n));
    }
    let u = ways.first()?.cross(n).normalized()?.as_vec();
    let v = n.cross(u);
    let wander = [u, v].map(|d| width(seen.iter().map(|s| s.dot(d))));
    let off = lever * fmath::hypot(wander[0], wander[1]);
    (off <= zone).then_some(Flat { normal, off })
}

/// How far apart the least and the most of `values` are.
fn width(values: impl Iterator<Item = f64>) -> f64 {
    let (lo, hi) = values.fold((f64::MAX, f64::MIN), |(lo, hi), v| (lo.min(v), hi.max(v)));
    hi - lo
}

fn compare(a: &Point3, b: &Point3) -> Ordering {
    a.x.total_cmp(&b.x)
        .then(a.y.total_cmp(&b.y))
        .then(a.z.total_cmp(&b.z))
}

/// `a` and `b` compared corner by corner.
fn order(a: &[Point3], b: &[Point3]) -> Ordering {
    a.iter()
        .zip(b)
        .map(|(p, q)| compare(p, q))
        .find(|o| o.is_ne())
        .unwrap_or(Ordering::Equal)
}

/// `ring` from the corner that makes it least, corner by corner: a ring that comes through its least
/// corner twice is still taken from one place, in a time that grows with its corners alone.
fn least_first(mut ring: Vec<Point3>) -> Vec<Point3> {
    let n = ring.len();
    let (mut i, mut j, mut same) = (0, 1, 0);
    while i < n && j < n && same < n {
        let (Some(a), Some(b)) = (ring.get((i + same) % n), ring.get((j + same) % n)) else {
            break;
        };
        match compare(a, b) {
            Ordering::Equal => {
                same += 1;
                continue;
            }
            Ordering::Greater => i += same + 1,
            Ordering::Less => j += same + 1,
        }
        if i == j {
            j += 1;
        }
        same = 0;
    }
    ring.rotate_left(i.min(j) % n.max(1));
    ring
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The answer is the same from every corner and the opposite walked back, also where the ring
    /// comes through its least corner twice, and also at the last height that is flat.
    #[test]
    fn a_rings_plane_is_the_same_from_every_corner_and_both_ways_round() {
        let p = |c: [f64; 3]| Point3::new(c[0], c[1], c[2]);
        let four = |h: f64| {
            let c = [
                [-0.3, 0.0, h],
                [0.0, -0.075, 0.0],
                [0.3, 0.0, h],
                [0.0, 0.1, 0.0],
            ];
            c.map(p).to_vec()
        };
        let six = |h: f64| {
            let c = [
                [-1.0, 0.0, 0.0],
                [2.0, -1.0, h],
                [3.0, 0.5, 0.0],
                [-1.0, 0.0, 0.0],
                [1.0, 2.0, h],
                [-0.5, 3.0, 0.0],
            ];
            c.map(p).to_vec()
        };
        let zone = 1e-5;
        let mut answers = [0, 0];
        for ring in [&four as &dyn Fn(f64) -> Vec<Point3>, &six] {
            for k in 0..400 {
                let corners = ring(f64::from(k) * 5e-8);
                let first = flat(&corners, 0.1, zone);
                let turned = first.map(|f| Flat {
                    normal: -f.normal,
                    ..f
                });
                answers[usize::from(first.is_some())] += 1;
                for start in 0..corners.len() {
                    let mut c = corners.clone();
                    c.rotate_left(start);
                    assert_eq!(flat(&c, 0.1, zone), first, "{k}, from {start}");
                    c.reverse();
                    assert_eq!(flat(&c, 0.1, zone), turned, "{k}, back from {start}");
                }
            }
        }
        assert!(answers.iter().all(|&n| n > 100), "{answers:?}");
        // a section that reaches ten times as far leaves the plane sooner
        assert!(flat(&four(5e-6), 0.1, zone).is_some());
        assert!(flat(&four(5e-6), 1.0, zone).is_none());
    }
}
