// Written for solidcorex. Apache-2.0.
//! A body's [`extent`] and the [`MeshTolerance`] spec for it ([`spec_for`]): the parts of the
//! pin's mesh options that read a body (the options themselves are in scx-tess-model).

use scx_brep::{Brep, EdgeShape};
use scx_num::vector3d::{Point3, Vec3};

use crate::error::TessError;
use crate::spec::TessSpec;
use scx_tess_model::MeshTolerance;

/// The spec for `body` under `tolerance`: [`MeshTolerance::spec`] at its [`extent`] and
/// resolution.
///
/// # Errors
///
/// As [`MeshTolerance::spec`].
pub fn spec_for(tolerance: &MeshTolerance, body: &Brep) -> Result<TessSpec, TessError> {
    tolerance.spec(extent(body), body.resolution())
}

/// A body's size (mm): twice the largest distance of a point from the points' centroid,
/// over its vertices and each edge's points at a quarter, a half and three quarters of its
/// interval. Unlike a box diagonal it does not change when the body is turned, so a placed
/// copy meshes like the original; the edges count, so a sphere closed along a seam is not
/// two poles' distance across. Zero for a body with no point.
#[must_use]
pub fn extent(body: &Brep) -> f64 {
    let mut points: Vec<Point3> = body.vertices().map(scx_brep::Vertex::point).collect();
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let (t0, t1) = (interval.min(), interval.max());
            points.extend((1..4).map(|i| curve.point(t0 + (t1 - t0) * f64::from(i) / 4.0)));
        }
    }
    points.retain(|p| p.is_finite());
    if points.is_empty() {
        return 0.0;
    }
    let sum = points
        .iter()
        .fold(Vec3::ZERO, |a, p| a + Vec3::new(p.x, p.y, p.z));
    let c = sum * (1.0 / points.len() as f64);
    let c = Point3::new(c.x, c.y, c.z);
    2.0 * points.iter().map(|p| (*p - c).length()).fold(0.0, f64::max)
}
