// Written for solidcorex. Apache-2.0.
//! [`shell_side`]: which side of one closed shell a point lies on (PT304), the ray step of
//! [`classify_point`](crate::classify_point) against that shell's faces alone.
//!
//! The pin asks the same of a shell (`is_inner_shell_of`, `find_infinite_region`, the ray
//! votes of `orient_body`): rays from a sample of one shell, against another, the first ray
//! that decides wins, and a ray that meets a crossing it cannot certify (the pin's limit
//! root, its newest form) decides nothing and the next is tried. Here the rays are
//! [`RAYS`](crate::RAYS) in order and a ray decides only where its nearest hit on the shell
//! is clean by [`classify_point`](crate::classify_point)'s rules (a transversal crossing, no
//! second hit and no edge or vertex within coincidence before it); the nearest hit is the
//! nearest by distance along the ray, as the pin's newest form picks it. So every answer is
//! certified, on analytic and NURBS faces alike, and a point no ray decides is `None`, never a
//! guess.

use scx_brep::{Brep, RegionId, ShellId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::rays::{Cast, RAYS, cast_in};

/// Which side of a closed shell a point lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ShellSide {
    /// On the side of the shell's faces that is this region: the region beside the shell's
    /// nearest face, toward the point.
    Of(RegionId),
    /// On the side that reaches infinity: no face of the shell is met (outside its box, or a
    /// ray that leaves it).
    Unbounded,
}

/// Which side of the closed shell `shell` the point `p` lies on, the body's other shells not
/// read; `None` when no ray of [`RAYS`](crate::RAYS) decides (the point within coincidence of
/// the shell, or every ray grazing it or meeting an edge).
///
/// The shell's box is the union of its faces' boxes, each holding its face grown by its
/// accuracy and the resolution, so a point outside it is [`ShellSide::Unbounded`] without a
/// ray. A ray that meets nothing of a closed shell has left it, so it too is `Unbounded`.
///
/// # Errors
///
/// [`BodyqRefusal::NotFinite`] for a point with a coordinate that is not finite;
/// [`BodyqRefusal::NoShell`] for a shell the body does not have; [`BodyqDefect::NoFaceBox`]
/// for a face of the shell that cannot be enclosed; and as
/// [`classify_point`](crate::classify_point) for the budget, the stop flag and a face the
/// intersection refuses.
pub fn shell_side(
    body: &Brep,
    shell: ShellId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ShellSide>, BodyqError> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    stop.check()?;
    let b = shell_box(body, shell)?;
    let Some(b) = b else {
        return Ok(Some(ShellSide::Unbounded));
    };
    if !b.contains_point(p, 0.0) {
        return Ok(Some(ShellSide::Unbounded));
    }
    let len = b.max_distance_to_point(p) * 1.0625 + 1.0;
    for &d in &RAYS {
        if let Cast::Clean(r) = cast_in(body, Some(shell), p, d, len, budget, stop)? {
            return Ok(Some(r.map_or(ShellSide::Unbounded, ShellSide::Of)));
        }
    }
    Ok(None)
}

/// The box of `shell`'s faces (`None` for a shell of none).
///
/// # Errors
///
/// [`BodyqRefusal::NoShell`] for a shell the body does not have, [`BodyqDefect::NoFaceBox`]
/// for a face that cannot be enclosed.
pub fn shell_box(body: &Brep, shell: ShellId) -> Result<Option<Extent3d>, BodyqError> {
    let s = body
        .shell(shell)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoShell { shell }))?;
    let mut b: Option<Extent3d> = None;
    for (f, _) in s.faces() {
        let fb = f
            .bounding_box()
            .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoFaceBox { face: f.id() }))?;
        b = Some(b.map_or(fb, |b| b.union(fb)));
    }
    Ok(b)
}
