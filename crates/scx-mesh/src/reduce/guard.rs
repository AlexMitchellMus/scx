// Written for solidcorex. Apache-2.0. Ported from solidcore at
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8, `mesh_reduce/collision.rs` (`conflicts` and its
// helpers). Changes: the orientations are `scx_num::predicates`' exact `orient2d` and
// `orient3d`, so the only uncertain answers left are degenerate triangles; the pin's
// float filter, its expansion arithmetic and the filter-range condition on the coplanar
// shortcut went with them. Points are `Point3`, ids `u32`. `Facet`'s certificates in front
// of them are scx's own: each bounds its rounding from the normal's derived error.
//! Whether two triangles of a mesh meet anywhere their shared vertices and edge do not
//! account for: reduction's guard against new self-intersections.
//!
//! The answer is exact: the orientations are exact predicates, so two triangles that
//! share only an indexed vertex or edge, and touch nowhere else, never conflict, however
//! close, and two that cross always do. A degenerate triangle (its corners on one line)
//! or a repeated id answers "conflict", so a guard built on this is never wrong in the
//! unsafe direction.
//!
//! Only the signs' agreement is ever read (same side, opposite sides, zero), so the sign
//! convention of `orient3d` (rows `a - d`, `b - d`, `c - d`) against the pin's (rows
//! `b - a`, `c - a`, `d - a`, the opposite sign) changes no answer.

use core::cmp::Ordering;

use scx_num::predicates::{orient2d, orient3d};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::protect::FaceNormal;

/// A triangle's corners.
pub(super) type Tri = [Point3; 3];

/// One triangle of a pair to test: its vertices, its corners and its normal, when its
/// arithmetic gives one.
#[derive(Debug, Clone, Copy)]
pub(super) struct Facet {
    pub(super) ids: [u32; 3],
    pub(super) points: Tri,
    pub(super) normal: Option<FaceNormal>,
}

impl Facet {
    /// Whether the plane of this triangle, whose normal is `normal`, certainly keeps `other`
    /// off it: every corner of `other` that is not a shared vertex is strictly on one side,
    /// so the two meet at most at the shared vertices and edge.
    fn plane_clears(&self, normal: &FaceNormal, other: &Self) -> bool {
        let mut seen = 0;
        for (id, &p) in other.ids.iter().zip(&other.points) {
            if self.ids.contains(id) {
                continue;
            }
            let side = normal.side(self.points[0], p);
            if side == 0 || side == -seen {
                return false;
            }
            seen = side;
        }
        seen != 0
    }

    /// Whether both triangles run one edge, in opposite senses.
    fn winds_with(&self, other: &Self) -> bool {
        edges(self.ids)
            .into_iter()
            .any(|(p, q)| edges(other.ids).contains(&(q, p)))
    }

    /// Whether a direction in this triangle's plane (its normal `normal`), across one of its
    /// edges, certainly has all of this triangle above all of `other`: for two triangles
    /// that share no vertex.
    fn edge_clears(&self, normal: &FaceNormal, other: &Self) -> bool {
        let [a, b, c] = self.points;
        [(a, b), (b, c), (c, a)].into_iter().any(|(p, q)| {
            let up = normal.across(q - p);
            let low = self
                .points
                .iter()
                .fold(f64::INFINITY, |low, &x| low.min(reach(up, p, x).0));
            let high = other
                .points
                .iter()
                .fold(f64::NEG_INFINITY, |high, &x| high.max(reach(up, p, x).1));
            high < low
        })
    }

    /// Whether a direction certainly has this triangle above and `other` below the one
    /// vertex they share. The direction is the difference of the two triangles' middle
    /// directions from it.
    fn corner_clears(&self, other: &Self) -> bool {
        let Some((v, at)) = self
            .ids
            .iter()
            .zip(self.points)
            .find(|(id, _)| other.ids.contains(id))
        else {
            return false;
        };
        let middle = |t: &Self| {
            t.points.iter().fold(Vec3::splat(0.0), |sum, &p| {
                let d = p - at;
                let size = d.x.abs() + d.y.abs() + d.z.abs();
                if size > 0.0 {
                    sum + d * size.recip()
                } else {
                    sum
                }
            })
        };
        let up = middle(self) - middle(other);
        let off = |t: &Self, clear: fn((f64, f64)) -> bool| {
            t.ids
                .iter()
                .zip(t.points)
                .all(|(id, p)| id == v || clear(reach(up, at, p)))
        };
        off(self, |(low, _)| low > 0.0) && off(other, |(_, high)| high < 0.0)
    }

    /// Whether the two triangles meet anywhere but at their shared vertices and edge: the
    /// answer of [`conflicts`], from float certificates when one proves the two apart, and
    /// from the exact predicates when none does.
    ///
    /// The triangles are a mesh's: one vertex id is one point in both.
    pub(super) fn conflicts(&self, other: &Self) -> bool {
        !self.certainly_apart(other) && conflicts(self.ids, self.points, other.ids, other.points)
    }

    /// Whether float arithmetic with a bound on its rounding proves the two apart. Each
    /// needs a normal, which proves it has an area.
    fn certainly_apart(&self, other: &Self) -> bool {
        let (Some(n), Some(m)) = (&self.normal, &other.normal) else {
            return false;
        };
        self.plane_clears(n, other) || other.plane_clears(m, self) || self.side_by_side(n, other, m)
    }

    /// Whether two triangles in one plane, or nearly, are certainly apart.
    fn side_by_side(&self, n: &FaceNormal, other: &Self, m: &FaceNormal) -> bool {
        match self.ids.iter().filter(|id| other.ids.contains(id)).count() {
            0 => self.edge_clears(n, other) || other.edge_clears(m, self),
            1 => self.corner_clears(other),
            // Two triangles on one edge meet off it only when they lie in one plane on one
            // side of the edge; running the edge in opposite senses, their normals are then
            // opposite. Normals certainly not opposite rule that out.
            2 => n.within(*m, 0.0) && self.winds_with(other),
            _ => false,
        }
    }
}

/// The three directed edges of a triangle.
const fn edges([a, b, c]: [u32; 3]) -> [(u32, u32); 3] {
    [(a, b), (b, c), (c, a)]
}

/// Bounds on `up · (p - from)`, low then high, for exactly the direction `up`.
///
/// The difference's three components each err by at most `ε/2` of themselves, and the dot
/// product by at most `3ε/2` of the sum of its terms' sizes: `2ε` of that sum in all, taken
/// as `4ε` so the bound's own rounding is inside it, and a floor far above any underflow.
fn reach(up: Vec3, from: Point3, p: Point3) -> (f64, f64) {
    let d = p - from;
    let (x, y, z) = (up.x * d.x, up.y * d.y, up.z * d.z);
    let (s, size) = (x + y + z, x.abs() + y.abs() + z.abs());
    let error = 4.0 * f64::EPSILON * size + 1.0e-250;
    if error.is_finite() {
        (s - error, s + error)
    } else {
        // An overflow bounds nothing, and must not reach `min` and `max` as a NaN.
        (f64::NEG_INFINITY, f64::INFINITY)
    }
}

const fn sign(o: Ordering) -> i8 {
    match o {
        Ordering::Greater => 1,
        Ordering::Less => -1,
        Ordering::Equal => 0,
    }
}

/// The sign of the orientation of `a`, `b`, `c`, `d`. Exact.
fn orient3(a: Point3, b: Point3, c: Point3, d: Point3) -> i8 {
    sign(orient3d(a, b, c, d))
}

/// The point projected along `axis`: (y, z), (z, x) or (x, y).
const fn project(p: Point3, axis: usize) -> Point2 {
    match axis {
        0 => Point2::new(p.y, p.z),
        1 => Point2::new(p.z, p.x),
        _ => Point2::new(p.x, p.y),
    }
}

/// The sign of the orientation of `a`, `b`, `c` projected along `axis`. Exact.
fn orient2(a: Point3, b: Point3, c: Point3, axis: usize) -> i8 {
    sign(orient2d(
        project(a, axis),
        project(b, axis),
        project(c, axis),
    ))
}

/// The three rotations of a triangle's corners: each corner first once, order kept.
const fn rotations<T: Copy>(t: [T; 3]) -> [[T; 3]; 3] {
    [[t[0], t[1], t[2]], [t[1], t[2], t[0]], [t[2], t[0], t[1]]]
}

/// The first axis along which the triangle projects to a non-degenerate one; `None` when
/// its corners are on one line.
fn projection(t: Tri) -> Option<usize> {
    (0..3).find(|&axis| orient2(t[0], t[1], t[2], axis) != 0)
}

fn point_inside(p: Point3, t: Tri, axis: usize) -> bool {
    let s = [
        orient2(t[0], t[1], p, axis),
        orient2(t[1], t[2], p, axis),
        orient2(t[2], t[0], p, axis),
    ];
    !s.contains(&1) || !s.contains(&-1)
}

/// Whether two coplanar projected segments meet anywhere other than their shared indexed
/// endpoint or their identical indexed edge.
fn segments(a: ([u32; 2], [Point3; 2]), b: ([u32; 2], [Point3; 2]), axis: usize) -> Option<bool> {
    let (ai, ap) = a;
    let (bi, bp) = b;
    let s = [
        orient2(ap[0], ap[1], bp[0], axis),
        orient2(ap[0], ap[1], bp[1], axis),
        orient2(bp[0], bp[1], ap[0], axis),
        orient2(bp[0], bp[1], ap[1], axis),
    ];
    if s[0] * s[1] > 0 || s[2] * s[3] > 0 {
        return Some(false);
    }
    let shared = [bi.contains(&ai[0]), bi.contains(&ai[1])];
    if s == [0; 4] {
        let dims = match axis {
            0 => [1, 2],
            1 => [2, 0],
            _ => [0, 1],
        };
        let at = |p: Point3, d: usize| match d {
            0 => p.x,
            1 => p.y,
            _ => p.z,
        };
        let dim = dims.into_iter().find(|&d| at(ap[0], d) != at(ap[1], d))?;
        let (a0, a1, b0, b1) = (
            at(ap[0], dim),
            at(ap[1], dim),
            at(bp[0], dim),
            at(bp[1], dim),
        );
        let lo = a0.min(a1).max(b0.min(b1));
        let hi = a0.max(a1).min(b0.max(b1));
        if lo > hi {
            return Some(false);
        }
        if shared == [true, true] {
            return Some(false);
        }
        if shared[0] != shared[1] && lo == hi {
            let p = if shared[1] { ap[1] } else { ap[0] };
            return Some(at(p, dim) != lo);
        }
        return Some(true);
    }
    Some(shared[0] == shared[1])
}

fn coplanar_segment(
    ids: [u32; 2],
    p: [Point3; 2],
    ti: [u32; 3],
    t: Tri,
    axis: usize,
) -> Option<bool> {
    for (&id, &point) in ids.iter().zip(&p) {
        if !ti.contains(&id) && point_inside(point, t, axis) {
            return Some(true);
        }
    }
    for (r, rp) in rotations(ti).into_iter().zip(rotations(t)) {
        if segments((ids, p), ([r[0], r[1]], [rp[0], rp[1]]), axis)? {
            return Some(true);
        }
    }
    Some(false)
}

/// A separating edge certifies disjoint interiors. Boundary contact is safe only when every
/// vertex of the other triangle on the line is an indexed endpoint of that edge.
fn coplanar_separated(ai: [u32; 3], a: Tri, bi: [u32; 3], b: Tri, axis: usize) -> Option<bool> {
    for (ids, t, other_ids, other) in [(ai, a, bi, b), (bi, b, ai, a)] {
        for (r, rp) in rotations(ids).into_iter().zip(rotations(t)) {
            let interior = orient2(rp[0], rp[1], rp[2], axis);
            if interior == 0 {
                return None;
            }
            let separated = other_ids.iter().zip(&other).all(|(&other_id, &point)| {
                let side = orient2(rp[0], rp[1], point, axis);
                side != interior && (side != 0 || other_id == r[0] || other_id == r[1])
            });
            if separated {
                return Some(true);
            }
        }
    }
    Some(false)
}

fn edge_triangle(
    ids: [u32; 2],
    p: [Point3; 2],
    ti: [u32; 3],
    t: Tri,
    axis: usize,
    s: [i8; 2],
) -> Option<bool> {
    if s[0] * s[1] > 0 {
        return Some(false);
    }
    if s == [0, 0] {
        return coplanar_segment(ids, p, ti, t, axis);
    }
    if s[0] == 0 {
        return Some(!ti.contains(&ids[0]) && point_inside(p[0], t, axis));
    }
    if s[1] == 0 {
        return Some(!ti.contains(&ids[1]) && point_inside(p[1], t, axis));
    }
    let side = [
        orient3(p[0], p[1], t[0], t[1]),
        orient3(p[0], p[1], t[1], t[2]),
        orient3(p[0], p[1], t[2], t[0]),
    ];
    Some(!side.contains(&1) || !side.contains(&-1))
}

/// Whether triangles `a` (ids `ai`) and `b` (ids `bi`) meet anywhere but at their shared
/// indexed vertices and edge: `true` for such an intersection, for two triangles on the same
/// three ids, for a degenerate triangle, and for inconsistent ids (one id at two points).
fn conflicts(ai: [u32; 3], a: Tri, bi: [u32; 3], b: Tri) -> bool {
    classify(ai, a, bi, b).unwrap_or(true)
}

fn classify(ai: [u32; 3], a: Tri, bi: [u32; 3], b: Tri) -> Option<bool> {
    for (&aid, &ap) in ai.iter().zip(&a) {
        for (&bid, &bp) in bi.iter().zip(&b) {
            if aid == bid && ap != bp {
                return None;
            }
        }
    }
    if ai[0] == ai[1] || ai[1] == ai[2] || ai[2] == ai[0] {
        return None;
    }
    if bi[0] == bi[1] || bi[1] == bi[2] || bi[2] == bi[0] {
        return None;
    }
    let aa = projection(a)?;
    let ba = projection(b)?;
    if ai.iter().all(|id| bi.contains(id)) {
        return Some(true);
    }
    // With a common indexed edge, distinct planes meet only on that edge. In one plane, the
    // third vertices overlap exactly when they lie on the same side of the common edge.
    let shared = ai.iter().filter(|id| bi.contains(id)).count();
    if shared == 2 {
        // `ra` starts at a's corner off the common edge; `ob` is b's.
        let (_, ra) = rotations(ai)
            .into_iter()
            .zip(rotations(a))
            .find(|(r, _)| !bi.contains(&r[0]))?;
        let (_, ob) = bi.iter().zip(&b).find(|(id, _)| !ai.contains(id))?;
        if orient3(a[0], a[1], a[2], *ob) != 0 {
            return Some(false);
        }
        let side_a = orient2(ra[1], ra[2], ra[0], aa);
        let side_b = orient2(ra[1], ra[2], *ob, aa);
        return if side_a == 0 || side_b == 0 {
            None
        } else {
            Some(side_a == side_b)
        };
    }
    let mut a_side = [0; 3];
    for ((side, &id), &point) in a_side.iter_mut().zip(&ai).zip(&a) {
        if !bi.contains(&id) {
            *side = orient3(b[0], b[1], b[2], point);
        }
    }
    // The common indexed vertex lies on both planes. If every other vertex is strictly on
    // the same side, the triangles can touch only at that vertex. A zero at an unshared
    // vertex is not a certificate.
    let separated = |s: [i8; 3]| {
        s.iter().filter(|&&v| v == 0).count() == shared && (!s.contains(&1) || !s.contains(&-1))
    };
    if separated(a_side) {
        return Some(false);
    }
    let mut b_side = [0; 3];
    for ((side, &id), &point) in b_side.iter_mut().zip(&bi).zip(&b) {
        if !ai.contains(&id) {
            *side = orient3(a[0], a[1], a[2], point);
        }
    }
    if separated(b_side) {
        return Some(false);
    }
    if a_side == [0; 3] && b_side == [0; 3] && coplanar_separated(ai, a, bi, b, aa)? {
        return Some(false);
    }
    let edges = |ids: [u32; 3], t: Tri, side: [i8; 3]| {
        rotations(ids)
            .into_iter()
            .zip(rotations(t))
            .zip(rotations(side))
            .map(|((r, rp), rs)| ([r[0], r[1]], [rp[0], rp[1]], [rs[0], rs[1]]))
    };
    for ((ae, ap, asd), (be, bp, bsd)) in edges(ai, a, a_side).zip(edges(bi, b, b_side)) {
        if edge_triangle(ae, ap, bi, b, ba, asd)? || edge_triangle(be, bp, ai, a, aa, bsd)? {
            return Some(true);
        }
    }
    Some(false)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tri(t: [[f64; 3]; 3]) -> Tri {
        t.map(Point3::from_array)
    }

    #[test]
    fn coplanar_separation_matches_existing_edge_checks() {
        fn legacy(ai: [u32; 3], a: Tri, bi: [u32; 3], b: Tri, axis: usize) -> bool {
            for i in 0..3 {
                let j = (i + 1) % 3;
                if coplanar_segment([ai[i], ai[j]], [a[i], a[j]], bi, b, axis).unwrap()
                    || coplanar_segment([bi[i], bi[j]], [b[i], b[j]], ai, a, axis).unwrap()
                {
                    return true;
                }
            }
            false
        }

        let points = [[0., 0.], [2., 0.], [0., 2.], [2., 2.], [1., 0.], [1., 1.]];
        let permutations = [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        for axis in 0..3 {
            let points = points.map(|p: [f64; 2]| match axis {
                0 => Point3::new(3., p[0], p[1]),
                1 => Point3::new(p[1], 3., p[0]),
                _ => Point3::new(p[0], p[1], 3.),
            });
            let mut triangles = Vec::new();
            for i in 0..points.len() {
                for j in i + 1..points.len() {
                    for k in j + 1..points.len() {
                        if orient2(points[i], points[j], points[k], axis) != 0 {
                            triangles.push([i, j, k]);
                        }
                    }
                }
            }
            for &a_ids in &triangles {
                for &b_ids in &triangles {
                    if a_ids == b_ids {
                        continue;
                    }
                    for order_a in permutations {
                        for order_b in permutations {
                            let ai = order_a.map(|i| a_ids[i] as u32);
                            let bi = order_b.map(|i| b_ids[i] as u32);
                            let a = ai.map(|i| points[i as usize]);
                            let b = bi.map(|i| points[i as usize]);
                            let expected = legacy(ai, a, bi, b, axis);
                            if coplanar_separated(ai, a, bi, b, axis).unwrap() {
                                assert!(!expected, "{ai:?} {bi:?} axis {axis}");
                            }
                            assert_eq!(
                                conflicts(ai, a, bi, b),
                                expected,
                                "{ai:?} {bi:?} axis {axis}"
                            );
                        }
                    }
                }
            }
        }
        let a = tri([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]]);
        for (b, expected) in [
            ([[0., 0., 0.], [-1., 0., 0.], [0., -1., 0.]], true),
            ([[1., 0., 0.], [3., 0., 0.], [2., -1., 0.]], true),
            ([[3., 0., 0.], [4., 0., 0.], [3., -1., 0.]], false),
            ([[3., 1., 0.], [4., 1., 0.], [3., 2., 0.]], false),
        ] {
            let b = tri(b);
            let (ai, bi) = ([0, 1, 2], [3, 4, 5]);
            assert_eq!(legacy(ai, a, bi, b, 2), expected);
            assert_eq!(conflicts(ai, a, bi, b), expected);
            if expected {
                assert_eq!(coplanar_separated(ai, a, bi, b, 2), Some(false));
            }
        }
    }

    #[test]
    fn shared_edge_permutations_and_degeneracy() {
        let a = [[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]];
        for (point, expected) in [
            ([0., -1., 0.], false),
            ([1., 1., 0.], true),
            ([0., 0., 1.], false),
        ] {
            let b = [a[0], a[1], point];
            for order in [[0, 1, 2], [1, 0, 2], [2, 0, 1], [2, 1, 0]] {
                let ids = order.map(|id| if id == 2 { 3 } else { id });
                let t = [
                    b[order[0] as usize],
                    b[order[1] as usize],
                    b[order[2] as usize],
                ];
                assert_eq!(conflicts([0, 1, 2], tri(a), ids, tri(t)), expected);
                assert_eq!(conflicts(ids, tri(t), [0, 1, 2], tri(a)), expected);
            }
        }
        // A degenerate neighbour, and a shared id at two points.
        assert!(conflicts(
            [0, 1, 2],
            tri(a),
            [0, 1, 3],
            tri([a[0], a[1], [1., 0., 0.]])
        ));
        assert!(conflicts(
            [0, 1, 2],
            tri(a),
            [0, 1, 3],
            tri([a[0], [2.1, 0., 0.], [0., -1., 0.]])
        ));
    }

    #[test]
    fn adjacency_and_coplanar_overlaps() {
        let a = tri([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]]);
        let edge = tri([[2., 0., 0.], [0., 0., 0.], [0., -2., 0.]]);
        let overlap = tri([[2., 0., 0.], [0., 0., 0.], [1., 1., 0.]]);
        let vertex = tri([[0., 0., 0.], [-1., 0., 0.], [0., -1., 0.]]);
        assert!(!conflicts([0, 1, 2], a, [1, 0, 3], edge));
        assert!(conflicts([0, 1, 2], a, [1, 0, 3], overlap));
        assert!(!conflicts([0, 1, 2], a, [0, 3, 4], vertex));
        assert!(conflicts([0, 1, 2], a, [3, 4, 5], overlap));
        let contained = tri([[0.25, 0.25, 0.], [0.5, 0.25, 0.], [0.25, 0.5, 0.]]);
        assert!(conflicts([0, 1, 2], a, [3, 4, 5], contained));
        let folded = tri([[2., 0., 0.], [0., 0., 0.], [0., 0., 1.]]);
        assert!(!conflicts([0, 1, 2], a, [1, 0, 3], folded));
        // The same three ids twice.
        assert!(conflicts([0, 1, 2], a, [2, 1, 0], [a[2], a[1], a[0]]));
    }

    /// Every certificate agrees with the exact predicates, on pairs of a point set that share
    /// nothing, a vertex, an edge (either way round) or all three: lattice points, so many
    /// are coplanar, touching or degenerate, moved by nothing, by rounding or by more, at the
    /// origin and far from it.
    #[test]
    fn a_certificate_never_contradicts_the_exact_answer() {
        let mut state = 596_u64;
        let mut below = |n: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % n
        };
        // By shared vertices: pairs apart, and those a certificate proved.
        let mut apart = [0_u32; 4];
        let mut proven = [0_u32; 4];
        for (jitter, far) in [
            (0.0, 0.0),
            (1.0e-16, 0.0),
            (1.0e-9, 0.0),
            (0.1, 0.0),
            (0.0, 1.0e6),
            (1.0e-9, 1.0e6),
        ] {
            for _ in 0..4000 {
                let points: [Point3; 6] = core::array::from_fn(|_| {
                    Point3::from_array(core::array::from_fn(|_| {
                        far + below(4) as f64 + jitter * (below(1001) as f64 / 500.0 - 1.0)
                    }))
                });
                let mut facet = || {
                    let a = below(6);
                    let b = (a + 1 + below(5)) % 6;
                    let c = loop {
                        let c = below(6);
                        if c != a && c != b {
                            break c;
                        }
                    };
                    let ids = [a, b, c].map(|i| i as u32);
                    let points = ids.map(|i| points[i as usize]);
                    Facet {
                        ids,
                        points,
                        normal: FaceNormal::of(points),
                    }
                };
                let (a, b) = (facet(), facet());
                let shared = a.ids.iter().filter(|i| b.ids.contains(i)).count();
                let exact = conflicts(a.ids, a.points, b.ids, b.points);
                let certain = a.certainly_apart(&b);
                assert!(!(certain && exact), "{a:?} {b:?}");
                assert_eq!(a.conflicts(&b), exact, "{a:?} {b:?}");
                apart[shared] += u32::from(!exact);
                proven[shared] += u32::from(certain);
            }
        }
        // Most pairs apart are proven so, whatever they share.
        for shared in 0..3 {
            assert!(apart[shared] > 100, "{apart:?}");
            assert!(2 * proven[shared] > apart[shared], "{proven:?} {apart:?}");
        }
        assert_eq!((apart[3], proven[3]), (0, 0));
    }

    /// Coordinates whose differences overflow prove nothing.
    #[test]
    fn an_overflow_is_not_a_certificate() {
        let at = |x: f64| tri([[x, 0., 0.], [x, 1., 0.], [x, 0., 1.]]);
        let facet = |ids, points| Facet {
            ids,
            points,
            normal: FaceNormal::of(points),
        };
        let a = facet([0, 1, 2], at(f64::MAX));
        let b = facet([3, 4, 5], at(-f64::MAX));
        assert!(a.normal.is_some() && b.normal.is_some());
        let up = Vec3::new(1.0, 1.0, 1.0);
        assert_eq!(
            reach(up, a.points[0], b.points[0]),
            (f64::NEG_INFINITY, f64::INFINITY)
        );
        assert!(!a.side_by_side(&a.normal.unwrap(), &b, &b.normal.unwrap()));
    }

    #[test]
    fn crossing_and_disjoint_sheets() {
        let a = tri([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]]);
        let crossing = tri([[0.5, 0.5, -1.], [0.5, 0.5, 1.], [1., 0.5, 1.]]);
        let above = tri([[0., 0., 0.1], [2., 0., 0.1], [0., 2., 0.1]]);
        assert!(conflicts([0, 1, 2], a, [3, 4, 5], crossing));
        assert!(!conflicts([0, 1, 2], a, [3, 4, 5], above));
        assert!(conflicts([0, 1, 2], a, [3, 4, 5], tri([[0.; 3]; 3])));
        // Exact predicates decide a tiny triangle too: it lies below the sheet (the pin's
        // filter called this uncertain, so a conflict).
        let tiny = tri([[0., 0., 0.], [1.0e-200, 0., 0.], [0., 1.0e-200, 0.]]);
        assert!(!conflicts([0, 1, 2], tiny, [3, 4, 5], above));
        let tiny_crossing = tri([
            [1.0e-200, 1.0e-200, -1.0e-200],
            [1.0, 0.0, 1.0e-200],
            [0.0, 1.0, 1.0e-200],
        ]);
        assert!(conflicts([0, 1, 2], a, [3, 4, 5], tiny_crossing));
    }

    #[test]
    fn thin_sheet_crossing_and_separation() {
        let sheet = tri([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]]);
        let disjoint = tri([[0.2, 0.2, 1.0e-8], [1., 0.2, 1.0e-8], [0.2, 1., 1.0e-8]]);
        let crossing = tri([[0.2, 0.2, -1.0e-8], [1., 0.2, 1.0e-8], [0.2, 1., 1.0e-8]]);
        assert!(!conflicts([0, 1, 2], sheet, [3, 4, 5], disjoint));
        assert!(conflicts([0, 1, 2], sheet, [3, 4, 5], crossing));
        assert!(conflicts([3, 4, 5], crossing, [0, 1, 2], sheet));
    }
}
