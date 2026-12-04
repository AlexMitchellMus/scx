// Written for solidcorex. Apache-2.0.
//! Shaping a face to a smallest angle ([`crate::TessSpec::with_min_angle`], the pin's
//! `MeshSpec` and Ruppert shaping of its `mesh`), run by [`crate::curved::refine`] once
//! every triangle holds the face's chord bound.
//!
//! **A round.** Each triangle sharper than the angle in space, not on a pole and not
//! sharpest at a corner between two boundary segments (a corner of the boundary keeps its
//! angle), asks for a point at its circumcentre in space, carried to the scaled `uv` the face is
//! triangulated in by the triangle's own affine map (where that falls outside the
//! triangle's circle in `uv`, the circle's centre). The circumcircle of a constrained Delaunay triangle holds no point it can see, so the
//! new point is clear of every other by its radius; points of one round closer than half
//! their radius to one already taken wait for the next. A point inside a boundary segment's
//! diametral circle, or beyond a segment from the triangle (outside the face), is not added:
//! the segment is cut instead (Ruppert's rule). A boundary segment is an edge's, shared with
//! the face across it, so the cut is not made here: it is asked of the caller, which cuts the
//! edge at the segment's middle parameter and meshes every face again
//! ([`crate::face`]); the face's shaping goes on meanwhile, gathering every cut it asks.
//!
//! **Ending.** At most [`ROUNDS`] rounds a face and [`crate::face::CUT_ROUNDS`] rounds of
//! cuts a body; a segment no longer than [`SHORTEST`] zones in space is not cut. What is
//! left sharper is named, never hidden ([`crate::PlanStats::unshaped`]). The chord bound is
//! checked again after every round, as every triangle was before shaping: a point on the
//! surface only makes triangles smaller, and a cut edge's halves keep their bound (each
//! curve's bound grows with the step).

use scx_num::budget::Budget;
use scx_num::fmath::atan2;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, sqrt};

use crate::cdt::CdtError;
use crate::curved::{Points, corners};

/// The most shaping rounds one face runs (each a triangulation) before what is left is named.
pub(crate) const ROUNDS: usize = 24;

/// A boundary segment no longer than this many resolution zones in space is not cut: its
/// halves would be too short to tell apart.
const SHORTEST: f64 = 4.0;

/// How many segments or points a circumcentre is held against for one unit of budget.
///
/// One of them takes about 3 ns, and the mesher's other units about 300 ns each, so a unit for
/// every one would spend a budget in a hundredth of the time the caller meant by it. A hundred of
/// them is about a unit; this is the power of two below. Uncharged, a face whose shaping goes on
/// adding points runs for seconds within any budget.
const SCANS: u64 = 64;

/// The units for holding a circumcentre against `n` segments or points.
fn scans(n: usize) -> u64 {
    (n as u64).div_ceil(SCANS)
}

/// Adds to `added` (in `uv`) the circumcentres a round takes for the triangles `tris` of `s`
/// sharper than `min`, and to `s.splits` the boundary segments it would cut. `budget` is charged
/// for every segment and every point taken that a circumcentre is held against ([`scans`]).
///
/// # Errors
///
/// [`CdtError::Lost`] for a triangle index out of range, [`CdtError::Exhausted`] when the budget
/// runs out.
pub(crate) fn points(
    s: &mut Points,
    tris: &[[u32; 3]],
    min: f64,
    scale: (f64, f64),
    zone: f64,
    added: &mut Vec<Point2>,
    budget: &mut Budget,
) -> Result<(), CdtError> {
    let segs = sorted_segments(s);
    let mut taken: Vec<(Point2, f64)> = Vec::new();
    for t in tris {
        let angle = answerable(s, *t, zone, &segs).ok_or(CdtError::Lost)?;
        if angle.is_nan() || angle >= min {
            continue;
        }
        let [a, b, c] = t.map(|i| s.xy.get(i as usize).copied());
        let [pa, pb, pc] = t.map(|i| s.at.get(i as usize).copied());
        let (Some(a), Some(b), Some(c), Some(pa), Some(pb), Some(pc)) = (a, b, c, pa, pb, pc)
        else {
            return Err(CdtError::Lost);
        };
        let Some((plain, r)) = circle(a, b, c) else {
            continue;
        };
        // The circumcentre in space, carried to `uv`; where that falls outside the triangle's
        // circle in `uv` the point would not remove the triangle from the (planar) Delaunay
        // triangulation, so the circle's own centre is taken.
        let cc = circumcentre([pa, pb, pc])
            .map(|[wa, wb, wc]| {
                Point2::new(
                    wa * a.x + wb * b.x + wc * c.x,
                    wa * a.y + wb * b.y + wc * c.y,
                )
            })
            .filter(|p| dist2(*p, plain) < 0.81 * r * r)
            .unwrap_or(plain);
        let g = Point2::new((a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0);
        budget.charge(scans(s.segments.len()))?;
        let mut hit = false;
        for &[i, j] in &s.segments {
            let (Some(p), Some(q)) = (s.xy.get(i as usize), s.xy.get(j as usize)) else {
                return Err(CdtError::Lost);
            };
            let mid = Point2::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y));
            let half2 = 0.25 * dist2(*p, *q);
            if dist2(cc, mid) < half2 || crosses(g, cc, *p, *q) {
                hit = true;
                if let Some(pair) = cuttable(s, i, j, zone) {
                    s.splits.push(pair);
                }
            }
        }
        if hit {
            continue;
        }
        budget.charge(scans(taken.len()))?;
        if taken
            .iter()
            .any(|&(p, rp)| dist2(p, cc) < 0.25 * r.max(rp) * r.max(rp))
        {
            continue;
        }
        taken.push((cc, r));
        added.push(Point2::new(cc.x / scale.0, cc.y / scale.1));
    }
    Ok(())
}

/// The smallest angle in space over the triangles `tris` of `s` that shaping answers for
/// (none on a pole, none within the zone, none sharpest at a boundary corner), `PI / 3` when
/// there are none; `None` for an index out of range.
pub(crate) fn sharpest(s: &Points, tris: &[[u32; 3]], zone: f64) -> Option<f64> {
    let segs = sorted_segments(s);
    let mut least = core::f64::consts::FRAC_PI_3;
    for t in tris {
        least = least.min(answerable(s, *t, zone, &segs)?);
    }
    Some(least)
}

/// `t`'s smallest angle in space, or infinity for a triangle shaping does
/// not answer for: a corner on a pole, every side within the zone (a point to the body), or
/// its sharpest corner between two boundary segments.
fn answerable(s: &Points, t: [u32; 3], zone: f64, segs: &[(u32, u32)]) -> Option<f64> {
    let c = corners(s, t)?;
    if c.pole.iter().any(|&p| p) {
        return Some(f64::INFINITY);
    }
    let [a, b, d] = c.at;
    let longest = (b - a).length().max((d - b).length()).max((a - d).length());
    if longest <= zone {
        return Some(f64::INFINITY);
    }
    let mut best = (f64::INFINITY, 0);
    for k in 0..3 {
        let angle = corner_angle(c.at, k);
        if angle < best.0 {
            best = (angle, k);
        }
    }
    let (angle, k) = best;
    let at = |i: usize| t.get(i % 3).copied().unwrap_or(0);
    let side = |x: u32, y: u32| segs.binary_search(&(x.min(y), x.max(y))).is_ok();
    if side(at(k), at(k + 1)) && side(at(k), at(k + 2)) {
        return Some(f64::INFINITY);
    }
    Some(angle)
}

/// The angle in space at corner `k` of the triangle `p`.
fn corner_angle(p: [Point3; 3], k: usize) -> f64 {
    let at = |i: usize| p.get(i % 3).copied().unwrap_or(Point3::ORIGIN);
    let (o, u, v) = (at(k), at(k + 1), at(k + 2));
    let (x, y) = (u - o, v - o);
    atan2(x.cross(y).length(), x.dot(y))
}

/// The segments of `s` as sorted index pairs, each its smaller index first.
fn sorted_segments(s: &Points) -> Vec<(u32, u32)> {
    let mut segs: Vec<(u32, u32)> = s
        .segments
        .iter()
        .map(|&[i, j]| (i.min(j), i.max(j)))
        .collect();
    segs.sort_unstable();
    segs
}

/// The segment `[i, j]` of `s` as the mesh index pair of its edge's points, where it may be
/// cut: both ends on an edge, off a pole, and longer than [`SHORTEST`] zones in space.
fn cuttable(s: &Points, i: u32, j: u32, zone: f64) -> Option<[u32; 2]> {
    let (i, j) = (i as usize, j as usize);
    if *s.pole.get(i)? || *s.pole.get(j)? {
        return None;
    }
    let (p, q) = (*s.at.get(i)?, *s.at.get(j)?);
    if (q - p).length() <= SHORTEST * zone {
        return None;
    }
    let (a, b) = ((*s.mesh.get(i)?)?, (*s.mesh.get(j)?)?);
    Some([a.min(b), a.max(b)])
}

/// The centre of the circle through `a b c` and its radius, `None` for a degenerate triangle.
fn circle(a: Point2, b: Point2, c: Point2) -> Option<(Point2, f64)> {
    let (bx, by) = (b.x - a.x, b.y - a.y);
    let (cx, cy) = (c.x - a.x, c.y - a.y);
    let d = 2.0 * (bx * cy - by * cx);
    let (b2, c2) = (bx * bx + by * by, cx * cx + cy * cy);
    let ux = (cy * b2 - by * c2) / d;
    let uy = (bx * c2 - cx * b2) / d;
    let r = sqrt(ux * ux + uy * uy);
    (ux.is_finite() && uy.is_finite() && r > 0.0).then(|| (Point2::new(a.x + ux, a.y + uy), r))
}

/// The barycentric weights of the circumcentre in space of the triangle `p`, which carry it
/// to the face's `uv` through the triangle's own affine map (the pin's point at the
/// circumcentre in space, on a surface whose `uv` is not isometric); `None` for a degenerate
/// triangle.
fn circumcentre(p: [Point3; 3]) -> Option<[f64; 3]> {
    let [a, b, c] = p;
    let (x, y, z) = (
        (c - b).length_squared(),
        (a - c).length_squared(),
        (b - a).length_squared(),
    );
    let w = [x * (y + z - x), y * (z + x - y), z * (x + y - z)];
    let sum = w[0] + w[1] + w[2];
    (sum.is_finite() && sum > 0.0).then(|| w.map(|v| v / sum))
}

fn dist2(p: Point2, q: Point2) -> f64 {
    (p.x - q.x) * (p.x - q.x) + (p.y - q.y) * (p.y - q.y)
}

/// Whether the segment from `g` to `h` meets the segment from `p` to `q` (touching counts).
fn crosses(g: Point2, h: Point2, p: Point2, q: Point2) -> bool {
    let orient =
        |a: Point2, b: Point2, c: Point2| (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    let (d1, d2) = (orient(p, q, g), orient(p, q, h));
    let (d3, d4) = (orient(g, h, p), orient(g, h, q));
    let opposite = |x: f64, y: f64| (x <= 0.0 && y >= 0.0) || (x >= 0.0 && y <= 0.0);
    opposite(d1, d2) && opposite(d3, d4) && !(d1 == 0.0 && d2 == 0.0)
}

#[cfg(test)]
mod tests {
    use scx_num::budget::Budget;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;

    use super::{SCANS, points, scans};
    use crate::cdt::CdtError;
    use crate::curved::Points;

    /// Two flat triangles far from each other, each with a corner sharper than 0.2 rad, and `n`
    /// boundary segments far from both.
    fn two_slivers(n: usize) -> (Points, [[u32; 3]; 2]) {
        let mut s = Points::default();
        for x in [0.0, 100.0] {
            for (dx, y) in [(0.0, 0.0), (1.0, 0.0), (0.5, 0.05)] {
                s.xy.push(Point2::new(x + dx, y));
            }
        }
        for x in [0.0, 1.0] {
            s.xy.push(Point2::new(x, 1.0e4));
        }
        s.at.extend(s.xy.iter().map(|p| Point3::new(p.x, p.y, 0.0)));
        s.uv.extend_from_slice(&s.xy);
        s.mesh.resize(s.xy.len(), None);
        s.pole.resize(s.xy.len(), false);
        s.segments.resize(n, [6, 7]);
        (s, [[0, 1, 2], [3, 4, 5]])
    }

    #[test]
    fn a_unit_is_charged_for_every_sixty_four_begun() {
        let n = SCANS as usize;
        let got = [0, 1, n, n + 1, 2 * n, 2 * n + 1].map(scans);
        assert_eq!(got, [0, 1, 1, 2, 2, 3]);
    }

    /// Each of the two circumcentres is held against all 130 segments (3 units), the second
    /// against the first too (1 unit): 7 units are enough and 6 are not.
    #[test]
    fn a_round_charges_what_its_circumcentres_are_held_against() {
        let run = |units: u64| {
            let (mut s, tris) = two_slivers(130);
            let mut added = Vec::new();
            let done = points(
                &mut s,
                &tris,
                0.2,
                (1.0, 1.0),
                1e-6,
                &mut added,
                &mut Budget::new(units),
            );
            (done, added.len())
        };
        assert_eq!(run(7), (Ok(()), 2));
        assert!(matches!(run(6), (Err(CdtError::Exhausted(_)), 1)));
    }
}
