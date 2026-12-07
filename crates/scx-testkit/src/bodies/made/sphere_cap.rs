// Written for solidcorex. Apache-2.0.
//! The sphere cap: the part of a ball beyond a plane, so that its one spherical face is
//! bounded by the cut circle alone, about an axis other than the sphere's poles' (research
//! 87, QK2), closed by a flat disc.

use scx_brep::{Document, FaceId};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Plane, Sphere, Surface};

use super::Made;
use super::assembly::Assembly;
use super::error::{self, Defect, Dimension, MakeError};

/// The faces of a [`sphere_cap`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SphereCapFaces {
    /// The spherical face, its one loop the cut circle.
    pub sphere: FaceId,
    /// The flat disc that closes the cut, its normal along the frame's `-y`.
    pub disc: FaceId,
}

/// The part of the ball of `radius` about `frame`'s origin beyond the plane `y = offset`
/// (on the frame's `+y` side; `offset` must be positive: a cap of more than half the ball
/// would hold both poles inside its face, which finish refuses as `LoopOrientation`). The
/// sphere's poles are on the frame's z axis and its seam the meridian through its x axis, as
/// for [`sphere`](super::sphere); the cut circle runs about the y axis, so for `offset` near
/// zero it passes beside both poles.
///
/// # Errors
///
/// [`Refusal::Size`](super::Refusal::Size) for a radius not above the document's
/// resolution, or a cut circle's radius not above it; otherwise as
/// [`sphere`](super::sphere).
pub fn sphere_cap(
    frame: &Frame,
    radius: Length,
    offset: Length,
    doc: &Document,
) -> Result<Made<SphereCapFaces>, MakeError> {
    let floor = doc.resolution().zone();
    let r = error::size(Dimension::Radius, radius, floor)?;
    let d = offset.mm();
    let rho = error::size(
        Dimension::Radius,
        Length::from_mm((r * r - d * d).sqrt()),
        floor,
    )?;
    let surface = Surface::Sphere(Sphere::new(*frame, Length::from_mm(r), Sense::Forward)?);
    let o = frame.origin();
    let mut asm = Assembly::new(doc)?;
    // The cut circle: about the frame's y axis, counter-clockwise seen from `+y`, from the
    // frame's x direction.
    let cut = Frame::new(o + *frame.y() * d, *frame.y(), *frame.x())
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let (ring, _) = asm.circle(cut, rho)?;
    // Seen from outside the cap (from `+y`), the sphere's face lies counter-clockwise of
    // the cut; the disc (normal `-y`) lies clockwise of it.
    let sphere = asm.face(surface, &[vec![(ring, Sense::Forward)]])?;
    let under = Frame::new(cut.origin(), -*frame.y(), *frame.x())
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let disc = asm.face(
        Surface::Plane(Plane::new(under)),
        &[vec![(ring, Sense::Reversed)]],
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: SphereCapFaces { sphere, disc },
    })
}
