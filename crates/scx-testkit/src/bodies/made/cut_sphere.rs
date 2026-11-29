// Written for solidcorex. Apache-2.0.
//! The cut sphere: a ball with the cap beyond a plane cut off, so that its one spherical face
//! has a round inner loop, closed by a flat disc.

use scx_brep::{Document, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Plane, Sphere, Surface};
use std::f64::consts::PI;

use super::Made;
use super::assembly::Assembly;
use super::error::{self, Defect, Dimension, MakeError};

/// The faces of a [`cut_sphere`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CutSphereFaces {
    /// The spherical face: its outer loop the seam and the poles, its inner loop the cut.
    pub sphere: FaceId,
    /// The flat disc that closes the cut, its normal along the frame's y axis.
    pub disc: FaceId,
}

/// The ball of `radius` about `frame`'s origin without the part beyond the plane
/// `y = offset` (the cap on the frame's `+y` side). The seam is the meridian through the
/// frame's x axis and the poles are on its z axis, as for [`sphere`](super::sphere); the cut
/// circle of radius `sqrt(radius^2 - offset^2)` about the y axis meets neither the seam nor a
/// pole while `offset` is above zero, so the sphere's face has the whole of its natural
/// boundary and one more loop, inside it.
///
/// # Errors
///
/// [`Refusal::Size`](super::Refusal::Size) for a radius not above the document's resolution,
/// or an `offset` not between zero (exclusive) and the radius less the resolution;
/// otherwise as [`sphere`](super::sphere).
pub fn cut_sphere(
    frame: &Frame,
    radius: Length,
    offset: Length,
    doc: &Document,
) -> Result<Made<CutSphereFaces>, MakeError> {
    let floor = doc.resolution().zone();
    let r = error::size(Dimension::Radius, radius, floor)?;
    let d = error::size(Dimension::Height, offset, floor)?;
    let rho = error::size(
        Dimension::Radius,
        Length::from_mm((r * r - d * d).sqrt()),
        floor,
    )?;
    let surface = Surface::Sphere(Sphere::new(*frame, Length::from_mm(r), Sense::Forward)?);
    let (o, z) = (frame.origin(), *frame.z());
    let mut asm = Assembly::new(doc)?;
    let south = asm.vertex(o - z * r)?;
    let north = asm.vertex(o + z * r)?;
    let plane = Frame::new(o, -*frame.y(), -z).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let meridian = asm.edge(
        Curve::Circle(Circle::new(plane, Length::from_mm(r), Sense::Forward)?),
        Extent1d::new(0.0, PI).ok_or(MakeError::Defect(Defect::Interval))?,
        [south, north],
    )?;
    let (sp, np) = (asm.collapsed(south)?, asm.collapsed(north)?);
    // The cut circle: about the frame's y axis, counter-clockwise seen from `+y`, from the
    // frame's x direction.
    let cut = Frame::new(o + *frame.y() * d, *frame.y(), *frame.x())
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let (ring, _) = asm.circle(cut, rho)?;
    // Seen from outside the cap, the sphere's face lies clockwise of the cut; the disc
    // (normal `+y`) lies counter-clockwise of it.
    let sphere = asm.face(
        surface,
        &[
            vec![
                (meridian, Sense::Reversed),
                (sp, Sense::Forward),
                (meridian, Sense::Forward),
                (np, Sense::Forward),
            ],
            vec![(ring, Sense::Reversed)],
        ],
    )?;
    let disc = asm.face(
        Surface::Plane(Plane::new(cut)),
        &[vec![(ring, Sense::Forward)]],
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: CutSphereFaces { sphere, disc },
    })
}
