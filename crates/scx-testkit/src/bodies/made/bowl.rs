// Written for solidcorex. Apache-2.0.
//! [`bowl`]: a hemispherical shell, the seat a ball of its inner radius rests in (the
//! closed-form truth of `flush_contact`'s sphere case). Three faces: the seat (the concave
//! lower half of the inner sphere), the rim (the planar annulus at the frame's `z = 0`) and
//! the outside (the convex lower half of the outer sphere). Each sphere's loop runs round
//! its seam meridian at the frame's x axis, its south pole and its equator.

use std::f64::consts::FRAC_PI_2;

use scx_brep::{Document, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Plane, Sphere, Surface};

use super::Made;
use super::assembly::Assembly;
use super::error::{self, Defect, Dimension, MakeError};

/// The faces of a [`bowl`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BowlFaces {
    /// The concave inner hemisphere.
    pub seat: FaceId,
    /// The planar annulus at `z = 0`.
    pub rim: FaceId,
    /// The convex outer hemisphere.
    pub outside: FaceId,
}

/// A hemispherical shell about `frame`'s origin below its `z = 0`, between the spheres of
/// radius `inner` and `outer`.
///
/// # Errors
///
/// [`MakeError::Refused`] for an inner radius, or a wall (`outer - inner`), not above the
/// document's resolution.
pub fn bowl(
    frame: &Frame,
    inner: Length,
    outer: Length,
    doc: &Document,
) -> Result<Made<BowlFaces>, MakeError> {
    let floor = doc.resolution().zone();
    let r = error::size(Dimension::Radius, inner, floor)?;
    error::size(Dimension::Radius, Length::from_mm(outer.mm() - r), floor)?;
    let big = outer.mm();
    let (o, z) = (frame.origin(), *frame.z());
    let mut asm = Assembly::new(doc)?;
    // The equators, counter-clockwise about z from their vertices on the x axis.
    let (eq_in, v_in) = asm.circle(*frame, r)?;
    let (eq_out, v_out) = asm.circle(*frame, big)?;
    let meridian_plane =
        Frame::new(o, -*frame.y(), -z).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let quarter = Extent1d::new(0.0, FRAC_PI_2).ok_or(MakeError::Defect(Defect::Interval))?;
    let mut half = |radius: f64, top| -> Result<_, MakeError> {
        let south = asm.vertex(o - z * radius)?;
        let meridian = asm.edge(
            Curve::Circle(Circle::new(
                meridian_plane,
                Length::from_mm(radius),
                Sense::Forward,
            )?),
            quarter,
            [south, top],
        )?;
        Ok((meridian, asm.collapsed(south)?))
    };
    let (m_in, sp_in) = half(r, v_in)?;
    let (m_out, sp_out) = half(big, v_out)?;
    // The seat: on the sphere turned over (its z down, so its u runs clockwise about the
    // frame's z and its normal points in), counter-clockwise in uv: down the seam, along
    // the pole, up the seam a turn on, back along the equator.
    let down = Frame::new(o, -z, *frame.x()).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let seat = asm.face(
        Surface::Sphere(Sphere::new(down, Length::from_mm(r), Sense::Reversed)?),
        &[vec![
            (m_in, Sense::Reversed),
            (sp_in, Sense::Forward),
            (m_in, Sense::Forward),
            (eq_in, Sense::Forward),
        ]],
    )?;
    let outside = asm.face(
        Surface::Sphere(Sphere::new(*frame, Length::from_mm(big), Sense::Forward)?),
        &[vec![
            (m_out, Sense::Reversed),
            (sp_out, Sense::Forward),
            (m_out, Sense::Forward),
            (eq_out, Sense::Reversed),
        ]],
    )?;
    let rim = asm.face(
        Surface::Plane(Plane::new(*frame)),
        &[
            vec![(eq_out, Sense::Forward)],
            vec![(eq_in, Sense::Reversed)],
        ],
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: BowlFaces { seat, rim, outside },
    })
}
