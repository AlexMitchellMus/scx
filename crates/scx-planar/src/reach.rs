// Written for solidcorex. Apache-2.0. Ported from solidcore's `prism::reach` (#25657, PF123),
// first as ops `region_bound` (LP3-D).
//! [`reach_lower`]: how far a planar region reaches from a point along a direction, as a
//! proved lower bound, in outward-rounded interval arithmetic ([`Ivl`]). A query: it answers
//! with a proved bound or refuses.
//!
//! The bound of `(p - at) . d` over the outer loop is taken piece by piece: a line by its
//! ends, a cubic by its control points (its hull holds it), an arc and a circle by their
//! supporting circle (`c . d - r |d|`, tight for a whole circle), an ellipse arc by its whole
//! ellipse (`c . d - sqrt((A . d)^2 + (B . d)^2)` for semi-axes `A` and `B`). Every operation
//! is rounded outward, so the bound holds for the exact numbers stored. The bound is the
//! least over the outline, positive where the whole outline lies ahead of `at`; a caller that
//! wants only how far the region reaches back (SolidCraft's frame bend clearance) takes it
//! `min 0` itself, as the pin's caller does.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `prism::reach::region_reach_lower(&Region2, at, dx, dy)`, ops `region_reach_lower` | [`reach_lower`] on a checked [`Region`] |
//! | `projected_direction(x, y, onto)` with `region_reach_lower`, ops `region_reach_lower_projected` | [`reach_lower_along`] |
//! | `None` for an outline not finite, an empty loop or a conic of non-positive weight | none: a [`Region`] is finite, has a loop and holds neither; [`ReachError::NotFinite`] for the point, the direction or an overflow |
//! | an arc bounded by its stored radius | the larger of its two ends' distances from the centre, rounded up |
//! | `Seg2::Bezier`, `Seg2::Conic` | a region holds them as [`Segment::Bezier`] and [`Segment::Conic`] (any weight), each bounded by its control points' hull |
//!
//! The older pin's `region_inward_bound` (the same bound capped at 0) was ported here first
//! (LP3-D); the pin replaced it with `region_reach_lower`, and so does this module.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;

use crate::{Region, Segment};

/// Why [`reach_lower`] has no bound.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ReachError {
    /// The point or the direction is not finite, or a product overflows.
    NotFinite,
}

impl ReachError {
    /// Always [`ErrorKind::Refused`]: the input has no finite bound.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "reach_not_finite",
        }
    }
}

impl fmt::Display for ReachError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("the point or the direction is not finite"),
        }
    }
}

impl core::error::Error for ReachError {}

/// The proved lower bound of `(p - at) . d` over `region`'s outer loop: by its lines' ends,
/// the control hulls of its cubics and the supporting circles and ellipses of its arcs (the
/// module docs). Positive where the outline lies wholly ahead of `at`.
///
/// # Errors
///
/// [`ReachError::NotFinite`] for `at` or `d` not finite, or a bound that overflows.
pub fn reach_lower(region: &Region, at: Point2, d: Vec2) -> Result<f64, ReachError> {
    reach(region, at, [Ivl::from(d.x), Ivl::from(d.y)])
}

/// [`reach_lower`] along the 3-D direction `onto` as seen in the plane of the axes `x` and
/// `y`: the plane direction `(x . onto, y . onto)`, each dot product taken in interval
/// arithmetic so the bound holds for the rounding of its components (the pin's
/// `projected_direction`).
///
/// # Errors
///
/// As [`reach_lower`].
pub fn reach_lower_along(
    region: &Region,
    at: Point2,
    [x, y]: [Vec3; 2],
    onto: Vec3,
) -> Result<f64, ReachError> {
    let dot = |v: Vec3| {
        Ivl::from(v.x) * Ivl::from(onto.x)
            + Ivl::from(v.y) * Ivl::from(onto.y)
            + Ivl::from(v.z) * Ivl::from(onto.z)
    };
    reach(region, at, [dot(x), dot(y)])
}

fn reach(region: &Region, at: Point2, [dx, dy]: [Ivl; 2]) -> Result<f64, ReachError> {
    if !(at.x.is_finite() && at.y.is_finite() && dx.is_finite() && dy.is_finite()) {
        return Err(ReachError::NotFinite);
    }
    let rel = |p: Point2| {
        [
            Ivl::from(p.x) - Ivl::from(at.x),
            Ivl::from(p.y) - Ivl::from(at.y),
        ]
    };
    let project = |p: Point2| {
        let [x, y] = rel(p);
        x * dx + y * dy
    };
    let norm = (dx * dx + dy * dy).sqrt();
    let dist = |p: Point2, c: Point2| {
        let [x, y] = [
            Ivl::from(p.x) - Ivl::from(c.x),
            Ivl::from(p.y) - Ivl::from(c.y),
        ];
        (x * x + y * y).sqrt()
    };
    let mut lo = f64::INFINITY;
    let mut take = |b: Ivl| -> Result<(), ReachError> {
        if !b.is_finite() {
            return Err(ReachError::NotFinite);
        }
        lo = lo.min(b.lo);
        Ok(())
    };
    for seg in region.outer().segments() {
        match *seg {
            Segment::Line { start, end } => {
                take(project(start))?;
                take(project(end))?;
            }
            Segment::Arc {
                centre, start, end, ..
            } => {
                let r = Ivl::from(dist(start, centre).hull(dist(end, centre)).hi);
                take(project(centre) - r * norm)?;
            }
            Segment::Circle { centre, radius, .. } => {
                take(project(centre) - Ivl::from(radius.abs()) * norm)?;
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let a = Ivl::from(major.x) * dx + Ivl::from(major.y) * dy;
                // B = ratio * perp(major), perp the quarter turn counter-clockwise
                let b = (Ivl::from(-major.y) * dx + Ivl::from(major.x) * dy) * Ivl::from(ratio);
                take(project(centre) - (a * a + b * b).sqrt())?;
            }
            Segment::Cubic { start, c1, c2, end } => {
                for p in [start, c1, c2, end] {
                    take(project(p))?;
                }
            }
            // in the hull of its control points (positive weights)
            Segment::Conic {
                start, apex, end, ..
            } => {
                for p in [start, apex, end] {
                    take(project(p))?;
                }
            }
            Segment::Bezier(b) => {
                for &p in b.controls() {
                    take(project(p))?;
                }
            }
        }
    }
    if !lo.is_finite() {
        return Err(ReachError::NotFinite);
    }
    Ok(lo)
}
