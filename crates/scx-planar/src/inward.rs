// Written for solidcorex. Apache-2.0. Ported from solidcore's ops `region_bound` (LP3-D).
//! [`inward_bound`]: a proved lower bound of a region's outline along a direction, in
//! outward-rounded interval arithmetic ([`Ivl`]).
//!
//! The bound of `(p - at) . d` over the outer loop is taken piece by piece: a line by its
//! ends, a cubic by its control points (its hull holds it), an arc and a circle by their
//! supporting circle (`c . d - r |d|`, tight for a whole circle), an ellipse arc by its whole
//! ellipse (`c . d - sqrt((A . d)^2 + (B . d)^2)` for semi-axes `A` and `B`). Every operation
//! is rounded outward, so the bound holds for the exact numbers stored.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `region_inward_bound(&Region2, at, dx, dy)` | [`inward_bound`] on a checked [`Region`] |
//! | `region_inward_bound_dotted(.., x, y, radial)` | [`inward_bound_along`] |
//! | `Error::Refused` for an outline not finite or a conic of non-positive weight | none: a [`Region`] is finite and has neither; [`InwardBoundError::NotFinite`] for the point, the direction or an overflow |
//! | an arc bounded by its stored radius | the larger of its two ends' distances from the centre, rounded up |
//! | `Seg2::Bezier`, `Seg2::Conic` | a region holds them as [`Segment::Bezier`] and [`Segment::Conic`] (any weight), each bounded by its control points' hull |

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;

use crate::{Region, Segment};

/// Why [`inward_bound`] has no bound.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum InwardBoundError {
    /// The point or the direction is not finite, or a product overflows.
    NotFinite,
}

impl InwardBoundError {
    /// Always [`ErrorKind::Refused`]: the input has no finite bound.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "inward_bound_not_finite",
        }
    }
}

impl fmt::Display for InwardBoundError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("the point or the direction is not finite"),
        }
    }
}

impl core::error::Error for InwardBoundError {}

/// A lower bound, at most 0, of `(p - at) . d` over `region`'s outer loop, proved by the
/// control hulls of its cubics and the supporting circles and ellipses of its arcs.
///
/// # Errors
///
/// [`InwardBoundError::NotFinite`] for `at` or `d` not finite, or a bound that overflows.
pub fn inward_bound(region: &Region, at: Point2, d: Vec2) -> Result<f64, InwardBoundError> {
    inward(region, at, [Ivl::from(d.x), Ivl::from(d.y)])
}

/// [`inward_bound`] along the direction `(x . radial, y . radial)`: `radial` read in the
/// plane of the axes `x` and `y`, each dot product taken in interval arithmetic so the bound
/// holds for the rounding of its components.
///
/// # Errors
///
/// As [`inward_bound`].
pub fn inward_bound_along(
    region: &Region,
    at: Point2,
    [x, y]: [Vec3; 2],
    radial: Vec3,
) -> Result<f64, InwardBoundError> {
    let dot = |v: Vec3| {
        Ivl::from(v.x) * Ivl::from(radial.x)
            + Ivl::from(v.y) * Ivl::from(radial.y)
            + Ivl::from(v.z) * Ivl::from(radial.z)
    };
    inward(region, at, [dot(x), dot(y)])
}

fn inward(region: &Region, at: Point2, [dx, dy]: [Ivl; 2]) -> Result<f64, InwardBoundError> {
    if !(at.x.is_finite() && at.y.is_finite() && dx.is_finite() && dy.is_finite()) {
        return Err(InwardBoundError::NotFinite);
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
    let mut take = |b: Ivl| -> Result<(), InwardBoundError> {
        if !b.is_finite() {
            return Err(InwardBoundError::NotFinite);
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
        return Err(InwardBoundError::NotFinite);
    }
    Ok(lo.min(0.0))
}
