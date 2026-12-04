// Written for solidcorex. Apache-2.0.
//! The plane geometry of a mid-sheet (research 74 §34, BW11): what lies inside a thin wall
//! (so a face no wider than the wall, its rim, is told from one that needs a sheet of its
//! own), a planar polygon's area, a point dropped onto a plane, and a point's coordinates in
//! a plane's frame and back.
//!
//! | pin (`surface::mid_sheet`) | here |
//! |---|---|
//! | `wall_holds`: `bool`, `MAX_POINTS` 1,000,000 | [`wall_holds`]: [`Holds`] naming the first point out; no cap (one pass over the caller's slice) |
//! | its own `Frame { origin, x, y }` without a checked orthonormality | [`scx_num::frame::Frame`], square and unit by construction |
//! | `in_frame`, `from_frame`: `[f64; 2]` | [`Point2`] |
//! | `eroding_copies` (the nine copies) and ops `eroded` (their common part) | [`eroded`]: one function, the copies moved by [`Region::translated`], stopping at the first empty common part |

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, RegionBooleanError, RegionOp, boolean};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::face_pair::OutwardPlane;
use crate::reach::{finite, finite_point, positive, unit3};

/// A thin wall, as two faces that face each other bound it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Wall {
    /// A flat wall: the slab behind `face` (its outward normal points out of the wall),
    /// `thickness` deep.
    Flat {
        /// The wall's first face.
        face: OutwardPlane,
        /// The distance to the other face.
        thickness: Length,
    },
    /// A drafted wall: the wedge behind both faces (each face's outward normal points out of
    /// the wall), two planes tilted apart ([`drafted_planes`](crate::drafted_planes), #23826).
    Drafted {
        /// The wall's first face.
        first: OutwardPlane,
        /// The wall's second face.
        second: OutwardPlane,
    },
    /// A round wall: the shell between two radii about one axis.
    Round {
        /// A point on the axis.
        axis_point: Point3,
        /// The axis direction (any nonzero length).
        axis: Vec3,
        /// The inner face's radius.
        inner: Length,
        /// The outer face's radius (more than the inner).
        outer: Length,
    },
}

/// Whether points lie in a wall.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Holds {
    /// Every point lies in the wall, within the slack (also for no points).
    Yes,
    /// The point at this index is the first that does not.
    No {
        /// Its index in the slice.
        point: usize,
    },
}

/// Whether every one of `points` lies in `wall`, within `slack`: no farther in front of the
/// first face or behind the second than `slack` (flat), no farther in front of either face
/// than `slack` (drafted), or no nearer the axis than the inner radius less `slack` nor
/// farther than the outer radius and `slack` (round).
///
/// # Errors
///
/// Refused for a wall, point or slack that is not finite, a negative slack, a thickness or
/// radius not above zero, an outer radius no larger than the inner, or a normal or axis of
/// no length.
pub fn wall_holds(wall: &Wall, points: &[Point3], slack: Length) -> Result<Holds, BodyqError> {
    let slack = finite(slack.mm())?;
    if slack < 0.0 {
        return Err(BodyqError::Refused(BodyqRefusal::NotPositive));
    }
    for p in points {
        finite_point(*p)?;
    }
    match *wall {
        Wall::Flat { face, thickness } => {
            finite_point(face.point)?;
            let thickness = positive(thickness)?;
            let n = unit3(face.outward)?;
            // How deep behind the first face: 0 on it, the thickness on the other face.
            Ok(first_out(points, |p| {
                let depth = (face.point - p).dot(n);
                depth >= -slack && depth <= thickness + slack
            }))
        }
        Wall::Drafted { first, second } => {
            finite_point(first.point)?;
            finite_point(second.point)?;
            let (na, nb) = (unit3(first.outward)?, unit3(second.outward)?);
            // How far in front of each face: negative behind it, in the wall.
            Ok(first_out(points, |p| {
                p.distance_along(first.point, na) <= slack
                    && p.distance_along(second.point, nb) <= slack
            }))
        }
        Wall::Round {
            axis_point,
            axis,
            inner,
            outer,
        } => {
            finite_point(axis_point)?;
            let (inner, outer) = (positive(inner)?, positive(outer)?);
            if outer <= inner {
                return Err(BodyqError::Refused(BodyqRefusal::NotPositive));
            }
            let u = unit3(axis)?;
            Ok(first_out(points, |p| {
                let from = p - axis_point;
                let radial = (from - u * from.dot(u)).length();
                radial >= inner - slack && radial <= outer + slack
            }))
        }
    }
}

/// The first of `points` that is not `inside`.
fn first_out(points: &[Point3], inside: impl Fn(Point3) -> bool) -> Holds {
    points
        .iter()
        .position(|p| !inside(*p))
        .map_or(Holds::Yes, |point| Holds::No { point })
}

/// What is left of `regions` with their narrow parts worn away (#23826): what nine copies of
/// them share, the regions themselves and eight moved half of `width` in directions 45
/// degrees apart, the first along x, by the region Boolean at `res`.
///
/// Every point of the common part lies in the regions (the unmoved copy), and a disc of them
/// wider than `width` keeps its centre in all nine, so every part wider than `width` keeps
/// some area. A straight strip no wider than `width cos 22.5` degrees (about 0.92 `width`),
/// in any direction, keeps none: of the two opposite directions nearest its normal, each
/// within 22.5 degrees of it, the copies stand at least that far apart across it. The eight
/// directions are a sample of the disc's (the pin's eight), so a narrow part that bends or
/// branches (a thin ring, a web of strips) may keep some area too: the answer errs toward
/// keeping, never toward losing a part wider than `width`. Empty for no regions; it stops at
/// the first empty common part.
///
/// # Errors
///
/// - Refused for a `width` that is not finite or not above zero, and
///   ([`OutOfRange`](BodyqRefusal::OutOfRange)) for a copy moved past the representable range.
/// - [`BodyqUnsupported::Regions`] where the Boolean cannot settle a meet within `res`, an
///   operand has an ellipse arc or a cubic, or a moved copy's contacts came within `res`.
/// - [`BodyqDefect::Regions`] where its kept pieces do not close.
/// - [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`] from the budget and the stop.
pub fn eroded(
    regions: &[Region],
    width: Length,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Region>, BodyqError> {
    let width = positive(width)?;
    if regions.is_empty() {
        return Ok(Vec::new());
    }
    let step = width * 0.5;
    let mut common: Vec<Region> = regions.to_vec();
    for k in 0..8_u8 {
        let angle = f64::from(k) * PI / 4.0;
        let by = Vec2::new(fmath::cos(angle) * step, fmath::sin(angle) * step);
        let copy = regions
            .iter()
            .map(|r| r.translated(by))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|e| match e {
                PlanarError::NotFinite { .. } | PlanarError::OutOfRange { .. } => {
                    BodyqError::Refused(BodyqRefusal::OutOfRange)
                }
                _ => BodyqError::Unsupported(BodyqUnsupported::Regions(
                    RegionBooleanError::Undecided,
                )),
            })?;
        let a: Vec<&Region> = common.iter().collect();
        let b: Vec<&Region> = copy.iter().collect();
        common = match boolean(&a, &b, RegionOp::Intersect, res, budget, stop) {
            Ok(pieces) => pieces.into_iter().map(|p| p.region).collect(),
            Err(RegionBooleanError::Exhausted(e)) => return Err(e.into()),
            Err(RegionBooleanError::Stopped) => return Err(BodyqError::Cancelled),
            Err(RegionBooleanError::Defect) => {
                return Err(BodyqError::Defect(BodyqDefect::Regions));
            }
            Err(why) => return Err(BodyqError::Unsupported(BodyqUnsupported::Regions(why))),
        };
        if common.is_empty() {
            break;
        }
    }
    Ok(common)
}

/// The area of the planar polygon through `corners` in order, in mm squared: the length of
/// half the sum of the cross products of consecutive corners, measured from the first corner
/// so the products follow the polygon's size and not its distance from the origin (for a
/// polygon that is not planar, the area of its projection onto its best plane). Zero for fewer
/// than three corners.
///
/// # Errors
///
/// Refused for a corner that is not finite.
pub fn polygon_area(corners: &[Point3]) -> Result<f64, BodyqError> {
    for c in corners {
        finite_point(*c)?;
    }
    let Some(&o) = corners.first() else {
        return Ok(0.0);
    };
    let next = corners.iter().cycle().skip(1);
    let sum = corners
        .iter()
        .zip(next)
        .fold(Vec3::ZERO, |s, (a, b)| s + (*a - o).cross(*b - o));
    Ok(sum.length() * 0.5)
}

/// `point` dropped onto `plane` along its normal.
///
/// # Errors
///
/// Refused for a point or plane that is not finite, or a normal of no length.
pub fn onto_plane(plane: &OutwardPlane, point: Point3) -> Result<Point3, BodyqError> {
    finite_point(point)?;
    finite_point(plane.point)?;
    let n = unit3(plane.outward)?;
    Ok(point - n * point.distance_along(plane.point, n))
}

/// `point`'s coordinates in `frame`: how far along each of its x and y axes it stands from the
/// origin (the point dropped onto the frame's plane, read in its axes).
///
/// # Errors
///
/// Refused for a point that is not finite.
pub fn in_frame(frame: &Frame, point: Point3) -> Result<Point2, BodyqError> {
    finite_point(point)?;
    Ok(Point2::new(
        point.distance_along(frame.origin(), *frame.x()),
        point.distance_along(frame.origin(), *frame.y()),
    ))
}

/// The point at coordinates `uv` of `frame`.
///
/// # Errors
///
/// Refused for coordinates that are not finite.
pub fn from_frame(frame: &Frame, uv: Point2) -> Result<Point3, BodyqError> {
    finite(uv.x)?;
    finite(uv.y)?;
    Ok(frame.origin() + *frame.x() * uv.x + *frame.y() * uv.y)
}
