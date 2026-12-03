// Written for solidcorex. Apache-2.0. Ported from solidcore at
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8, `mesh_reduce/quadric.rs`. Changes: `Vec3`
// points, `scx_num::fmath::hypot`, and a non-finite point is the caller's to rule out
// (a mesh's positions are finite).
//! Area-weighted plane quadrics for endpoint-only mesh reduction.
//!
//! A face contributes `area * (n · x + d)^2`, with a unit normal `n`. As in Garland and
//! Heckbert, *Surface Simplification Using Quadric Error Metrics* (SIGGRAPH 1997), the sum
//! is a symmetric homogeneous 4×4 matrix. Each quadric stores its ten independent
//! coefficients, and merging is coefficient-wise addition; no position is moved.
//!
//! All points used with a set of quadrics are relative to one fixed origin of the mesh,
//! subtracted before construction and evaluation, which keeps a large translation out of
//! the plane offsets. The score orders candidates; it is not an error bound (the reported
//! deviation is the distance proof's).

use scx_num::fmath::hypot;
use scx_num::vector3d::Vec3;

/// The upper triangle of the symmetric homogeneous error matrix, in the order xx, xy, xz,
/// xw, yy, yz, yw, zz, zw, ww.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Quadric([f64; 10]);

impl Quadric {
    /// The area-weighted squared-distance quadric of the triangle `a`, `b`, `c`; `None`
    /// for a degenerate triangle or one whose arithmetic leaves the finite range.
    pub(super) fn from_triangle(a: Vec3, b: Vec3, c: Vec3) -> Option<Self> {
        let u = b - a;
        let v = c - a;
        let n = u.cross(v);
        let length = hypot(hypot(n.x, n.y), n.z);
        let area = length * 0.5;
        if !length.is_finite() || !area.is_normal() {
            return None;
        }
        let n = n.map(|x| x / length);
        let d = -n.dot(a);
        let q = Self([
            area * n.x * n.x,
            area * n.x * n.y,
            area * n.x * n.z,
            area * n.x * d,
            area * n.y * n.y,
            area * n.y * n.z,
            area * n.y * d,
            area * n.z * n.z,
            area * n.z * d,
            area * d * d,
        ]);
        q.0.into_iter().all(f64::is_finite).then_some(q)
    }

    /// The sum of two quadrics; `None` when a coefficient overflows.
    pub(super) fn merge(&self, other: &Self) -> Option<Self> {
        let mut sum = *self;
        for (value, rhs) in sum.0.iter_mut().zip(other.0) {
            *value += rhs;
        }
        // Every coefficient is read, with no early exit: one branch for the ten.
        sum.0
            .iter()
            .fold(true, |finite, x| finite & x.is_finite())
            .then_some(sum)
    }

    /// The quadric's value at `p`, clamped at zero (rounding can take the expanded
    /// positive-semidefinite form slightly below); `None` when it is not finite.
    pub(super) fn at(&self, p: Vec3) -> Option<f64> {
        let Self([xx, xy, xz, xw, yy, yz, yw, zz, zw, ww]) = *self;
        let Vec3 { x, y, z } = p;
        let value = xx * x * x
            + 2.0 * xy * x * y
            + 2.0 * xz * x * z
            + 2.0 * xw * x
            + yy * y * y
            + 2.0 * yz * y * z
            + 2.0 * yw * y
            + zz * z * z
            + 2.0 * zw * z
            + ww;
        value.is_finite().then_some(value.max(0.0))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    #[test]
    fn area_weighted_distance_and_accumulation() {
        // Area 3, plane z = 2; distance 4 gives 3 * 4² = 48.
        let q = Quadric::from_triangle(v(0., 0., 2.), v(3., 0., 2.), v(0., 2., 2.)).unwrap();
        assert_eq!(q.at(v(1., 1., 2.)), Some(0.0));
        assert_eq!(q.at(v(1., 1., 6.)), Some(48.0));
        assert_eq!(q.merge(&q).unwrap().at(v(1., 1., 6.)), Some(96.0));
        let reversed = Quadric::from_triangle(v(0., 0., 2.), v(0., 2., 2.), v(3., 0., 2.)).unwrap();
        assert_eq!(reversed.at(v(1., 1., 6.)), Some(48.0));
    }

    #[test]
    fn common_local_origin_removes_large_world_translation() {
        let origin = v(1.0e12, -1.0e12, 1.0e12);
        let q = Quadric::from_triangle(
            origin - origin,
            v(origin.x + 3.0, origin.y, origin.z) - origin,
            v(origin.x, origin.y + 2.0, origin.z) - origin,
        )
        .unwrap();
        assert_eq!(
            q.at(v(origin.x, origin.y, origin.z + 4.0) - origin),
            Some(48.0)
        );
    }

    #[test]
    fn rejects_degenerate_and_overflow() {
        let zero = Vec3::splat(0.0);
        assert!(Quadric::from_triangle(zero, v(1., 0., 0.), v(2., 0., 0.)).is_none());
        assert!(Quadric::from_triangle(zero, v(f64::MAX, 0., 0.), v(0., f64::MAX, 0.)).is_none());
        let q = Quadric::from_triangle(zero, v(1., 0., 0.), v(0., 1., 0.)).unwrap();
        assert!(q.merge(&q).unwrap().at(v(0., 0., f64::MAX)).is_none());
        assert!(
            Quadric([f64::MAX; 10])
                .merge(&Quadric([f64::MAX; 10]))
                .is_none()
        );
    }
}
