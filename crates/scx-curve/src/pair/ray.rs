// Written for solidcorex. Apache-2.0.
//! The point of a curve nearest a ray (the pin's `query::curve::closest_point_to_ray`, which
//! SolidCraft calls as solidcore-ops `curve::closest_to_ray`).

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use super::{PairGoal, Result, Seen};
use crate::property::PropertyError;
use crate::{Curve, Line};

/// Where a curve comes nearest a ray ([`Curve::nearest_to_ray`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RayNearest {
    /// The curve's parameter there.
    pub at: f64,
    /// The curve's point there.
    pub point: Point3,
    /// The ray's point nearest it.
    pub on_ray: Point3,
    /// How far along the ray `on_ray` is from the ray's origin.
    pub depth: f64,
    /// The distance from `point` to `on_ray`: within the tolerance asked of the least
    /// distance from the curve over its range to the ray, proved.
    pub distance: f64,
}

/// The pin's margin past the curve's farthest point when it closes the ray into a segment
/// (`closest_point_to_ray`: the box's farthest distance plus a millimetre). Any length at
/// least the farthest distance gives the ray's answer; the margin keeps the segment from
/// having no length when the curve lies at the origin.
const PAST_FARTHEST: f64 = 1.0;

impl Curve {
    /// The point of this curve over `over` nearest the ray from `ray`'s origin along its
    /// direction (the half `t >= 0` of the line): a pick through a view, which lands on the
    /// curve drawn under the pointer however the curve lies, where the curve's point nearest
    /// one point of the ray does so only when that point is the nearest one.
    ///
    /// The pin's route: the global nearest pair of the curve and the ray closed into a segment
    /// ([`Curve::pair_extreme`], [`PairGoal::Nearest`]) as far as the farthest point of the
    /// curve's enclosure over `over` from the origin, and a millimetre more. A curve point's foot
    /// on the ray is never farther from the origin than the point itself, so the segment's
    /// nearest point is the ray's. A ray pointing away from the curve is nearest it at its
    /// origin. The distance is within `tol` of the least, proved; the pin's was its solver's.
    ///
    /// Public for SolidCraft's welds (doc `weld_edge`, `weld_projection`, `weld_fusion`),
    /// which cut an arc where a zone's ray meets it, through the pin's
    /// `curve::closest_to_ray`. A body edge's pick (`scx_bodyq::pick`) answers another
    /// question, every stretch of the edge within an aperture of the ray, and keeps its own
    /// tube intersection.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::pair_extreme`]: [`PropertyError::Range`] for a range that is not a
    /// finite range of the curve (or whose enclosure is not finite),
    /// [`PropertyError::Tolerance`], [`PropertyError::Breaks`], [`PropertyError::Exhausted`]
    /// and [`PropertyError::Stopped`].
    pub fn nearest_to_ray(
        &self,
        over: Extent1d,
        ray: &Line,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<RayNearest> {
        let o = ray.origin();
        let range = PropertyError::Range { over };
        let d = ray.direction().normalized().ok_or(range)?.as_vec();
        let b = self.enclose_over(over.min(), over.max());
        let far = |i: scx_num::interval::Ivl, c: f64| (i.lo - c).abs().max((i.hi - c).abs());
        let (fx, fy, fz) = (far(b.x, o.x), far(b.y, o.y), far(b.z, o.z));
        let reach = (fx * fx + fy * fy + fz * fz).sqrt() + PAST_FARTHEST;
        let segment = Line::through(o, o + d * reach).map_err(|_| range)?;
        let whole = Extent1d::new(0.0, 1.0).ok_or(range)?;
        let curve = Curve::Line(segment);
        let found = self.pair_extreme(
            over,
            &curve,
            whole,
            PairGoal::Nearest,
            Seen::Whole,
            tol,
            budget,
            stop,
        )?;
        let [at, t] = found.at;
        let [point, on_ray] = found.points;
        Ok(RayNearest {
            at,
            point,
            on_ray,
            depth: t * reach,
            distance: found.distance,
        })
    }
}
