// Written for solidcorex. Apache-2.0.
//! Placements, bounds and ring areas of interchange geometry (the pin's
//! `faceted_exchange::geometry`, less its profile extrusion: [`crate::extrusion`]).
//!
//! Deviations: bounds are [`Extent3d`]s, not pairs of arrays; `relative` is
//! `Point3 - Point3`.

use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

/// Twice-halved shoelace sum: the signed area of a closed ring, positive counter-clockwise
/// (the pin's `eval::agreement::signed_area`). Summed in the ring's order.
#[must_use]
pub fn signed_area(ring: &[[f64; 2]]) -> f64 {
    0.5 * ring
        .iter()
        .zip(ring.iter().cycle().skip(1))
        .map(|(p, q)| p[0] * q[1] - q[0] * p[1])
        .sum::<f64>()
}

/// The box of actual source corners, without making a display mesh; `None` for no finite
/// corner.
pub fn bounds_of(points: impl IntoIterator<Item = Point3>) -> Option<Extent3d> {
    points.into_iter().collect::<Hull3d>().finish()
}

/// Positive overlap on every axis, excluding contacts within `tolerance` millimetres.
#[must_use]
pub fn boxes_overlap(a: &Extent3d, b: &Extent3d, tolerance: f64) -> bool {
    let (lo, hi, other_lo, other_hi) = (
        a.min().to_array(),
        a.max().to_array(),
        b.min().to_array(),
        b.max().to_array(),
    );
    lo.into_iter()
        .zip(hi)
        .zip(other_lo.into_iter().zip(other_hi))
        .all(|((a, b), (c, d))| c < b - tolerance && d > a + tolerance)
}

/// Unit direction of a planar heading in radians, measured from positive X.
#[must_use]
pub fn heading_direction(radians: f64) -> [f64; 2] {
    let (sin, cos) = fmath::sin_cos(radians);
    [cos, sin]
}

/// Origin and reference axes of an interchange placement, as the file gives them (not made
/// unit or square: [`crate::sweep::Frame`] squares one). Lengths are in millimetres.
#[derive(Debug, Clone, PartialEq)]
pub struct Placement {
    /// Origin in parent coordinates.
    pub origin: Point3,
    /// Positive local X in parent coordinates.
    pub x_axis: Vec3,
    /// Positive local Z in parent coordinates.
    pub z_axis: Vec3,
}

impl Default for Placement {
    /// The parent frame itself.
    fn default() -> Self {
        Self {
            origin: Point3::ORIGIN,
            x_axis: Vec3::X,
            z_axis: Vec3::Z,
        }
    }
}

impl Placement {
    /// Local Y completes the right-handed basis.
    #[must_use]
    pub fn y_axis(&self) -> Vec3 {
        self.z_axis.cross(self.x_axis)
    }

    /// The map from local to parent coordinates.
    #[must_use]
    pub fn to_affine(&self) -> Affine {
        Affine::from_axes(self.x_axis, self.y_axis(), self.z_axis, self.origin)
    }

    /// Whether this frame coincides with the parent frame.
    #[must_use]
    pub fn is_identity(&self) -> bool {
        self == &Self::default()
    }

    /// Map a point (including the origin's translation) to parent coordinates.
    #[must_use]
    pub fn transform_point(&self, point: Point3) -> Point3 {
        self.to_affine().apply(point)
    }

    /// Map a direction, without translation, to parent coordinates.
    #[must_use]
    pub fn transform_dir(&self, direction: Vec3) -> Vec3 {
        self.to_affine().apply_vec(direction)
    }

    /// Express `child` in the frame that contains `parent`.
    #[must_use]
    pub fn compose(parent: &Self, child: &Self) -> Self {
        Self {
            origin: parent.transform_point(child.origin),
            x_axis: parent.transform_dir(child.x_axis),
            z_axis: parent.transform_dir(child.z_axis),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn placement_composes_and_transforms() {
        let parent = Placement {
            origin: Point3::new(100., 0., 3000.),
            x_axis: Vec3::Y,
            ..Placement::default()
        };
        let child = Placement {
            origin: Point3::new(2., 3., 4.),
            ..Placement::default()
        };
        let placed = Placement::compose(&parent, &child);
        // Truth by hand: parent X = +Y, Y = Z × X = -X, Z = +Z.
        assert_eq!(placed.origin, Point3::new(97., 2., 3004.));
        assert_eq!(
            placed.transform_point(Point3::new(1., 2., 3.)),
            Point3::new(95., 3., 3007.)
        );
        assert_eq!(
            placed.transform_dir(Vec3::new(1., 2., 3.)),
            Vec3::new(-2., 1., 3.)
        );
        assert!(Placement::default().is_identity() && !placed.is_identity());
    }

    #[test]
    fn boxes_touching_within_the_tolerance_do_not_overlap() {
        let a = bounds_of([Point3::ORIGIN, Point3::new(1., 1., 1.)]).unwrap();
        let touching = bounds_of([Point3::new(1., 0., 0.), Point3::new(2., 1., 1.)]).unwrap();
        let inside = bounds_of([Point3::new(0.5, 0., 0.), Point3::new(2., 1., 1.)]).unwrap();
        assert!(!boxes_overlap(&a, &touching, 1e-6));
        assert!(boxes_overlap(&a, &inside, 1e-6));
        assert!(bounds_of([]).is_none());
        assert_eq!(signed_area(&[[0., 0.], [2., 0.], [2., 3.]]), 3.);
    }
}
