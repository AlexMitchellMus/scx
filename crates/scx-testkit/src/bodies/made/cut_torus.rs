// Written for solidcorex. Apache-2.0.
//! The cut torus: a ring torus with the part above a plane square to its axis cut off, so
//! that its one toroidal face is bounded by two parallels, closed by a flat annulus.

use std::f64::consts::{PI, TAU};

use scx_brep::{Document, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Plane, Surface, Torus};

use super::Made;
use super::assembly::Assembly;
use super::error::{self, Defect, Dimension, MakeError, Refusal};

/// The faces of a [`cut_torus`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CutTorusFaces {
    /// The toroidal face: bounded by the two cut parallels and the meridian seam.
    pub torus: FaceId,
    /// The flat annulus that closes the cut, its normal along the frame's z axis.
    pub annulus: FaceId,
}

/// The ring torus of [`torus`](super::torus) (tube of radius `minor` about the frame's z
/// axis at `major`) without the part above the plane `z = offset`. The plane cuts the tube
/// in two parallels of radii `major +- sqrt(minor^2 - offset^2)`, each a closed edge from
/// its vertex on the frame's x axis; the seam is the meridian through the frame's x axis,
/// from the inner parallel's vertex down round the tube's underside to the outer's. So the
/// torus face covers the minor angle `v` over `[pi - a, 2 pi + a]`, `a = asin(offset /
/// minor)`, and the annulus closes it: 2 vertices, 3 edges, 2 faces, exact pcurves.
///
/// # Errors
///
/// [`Refusal::Size`] for a radius not above the document's resolution, or an `offset` not
/// between zero (exclusive) and the minor radius less the resolution;
/// [`Refusal::SelfIntersecting`] when the inner parallel's radius is not above the
/// resolution (the cut would reach the axis); otherwise as [`torus`](super::torus).
pub fn cut_torus(
    frame: &Frame,
    major: Length,
    minor: Length,
    offset: Length,
    doc: &Document,
) -> Result<Made<CutTorusFaces>, MakeError> {
    let floor = doc.resolution().zone();
    let big = error::size(Dimension::Major, major, floor)?;
    let small = error::size(Dimension::Minor, minor, floor)?;
    let h = error::size(Dimension::Height, offset, floor)?;
    let c = error::size(
        Dimension::Radius,
        Length::from_mm((small * small - h * h).max(0.0).sqrt()),
        floor,
    )?;
    if big - c <= floor.mm() {
        return Err(MakeError::Refused(Refusal::SelfIntersecting {
            major: big,
            minor: small,
        }));
    }
    let surface = Surface::Torus(Torus::new(
        *frame,
        Length::from_mm(big),
        Length::from_mm(small),
        Sense::Forward,
    )?);
    let (o, x, y, z) = (frame.origin(), *frame.x(), *frame.y(), *frame.z());
    let mut asm = Assembly::new(doc)?;
    // The two parallels in the cut plane, counter-clockwise about z from the x axis.
    let cut = Frame::new(o + z * h, z, x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let (inner, vi) = asm.circle(cut, big - c)?;
    let (outer, vo) = asm.circle(cut, big + c)?;
    // The meridian about the tube's centre on the x axis, its angle the torus's v (as the
    // torus's seam: x the frame's, z its -y, so y the frame's z), from the inner parallel
    // at `pi - a` down round the underside to the outer at `2 pi + a`.
    let a = fmath::asin((h / small).clamp(-1.0, 1.0));
    let plane = Frame::new(o + x * big, -y, x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let meridian = asm.edge(
        Curve::Circle(Circle::new(plane, Length::from_mm(small), Sense::Forward)?),
        Extent1d::new(PI - a, TAU + a).ok_or(MakeError::Defect(Defect::Interval))?,
        [vi, vo],
    )?;
    // Counter-clockwise in uv: along the inner parallel (the least v), up the meridian a
    // period on in u, back along the outer parallel, down the meridian.
    let torus = asm.face(
        surface,
        &[vec![
            (inner, Sense::Forward),
            (meridian, Sense::Forward),
            (outer, Sense::Reversed),
            (meridian, Sense::Reversed),
        ]],
    )?;
    let annulus = asm.face(
        Surface::Plane(Plane::new(cut)),
        &[
            vec![(outer, Sense::Forward)],
            vec![(inner, Sense::Reversed)],
        ],
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: CutTorusFaces { torus, annulus },
    })
}
