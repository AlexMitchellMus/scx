// Written for solidcorex. Apache-2.0.
//! [`countersink`]: a round block with a conical hole through it, the seat a frustum of the
//! hole's radii rests in (the closed-form truth of `flush_contact`'s cone case, research 74
//! §48c). Four faces: the seat (the concave cone of the hole), the top and bottom annuli and
//! the outside cylinder. The seat's loop runs along the top rim, down its seam ruling at the
//! frame's x axis, back along the bottom rim and up the seam.

use scx_brep::{Document, FaceId};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Cone, Cylinder, Plane, Surface};

use super::Made;
use super::assembly::Assembly;
use super::cylinder::rim;
use super::error::{self, Dimension, MakeError};

/// The faces of a [`countersink`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CountersinkFaces {
    /// The concave conical hole.
    pub seat: FaceId,
    /// The annulus on `z = height`, its normal `+z`.
    pub top: FaceId,
    /// The annulus on `z = 0`, its normal `-z`.
    pub bottom: FaceId,
    /// The convex outer cylinder.
    pub outside: FaceId,
}

/// The cylinder of radius `outer` about `frame`'s z axis from `z = 0` to `z = height`, less
/// the frustum hole from `radii[0]` at `z = 0` to `radii[1]` at `z = height`.
///
/// # Errors
///
/// [`Refusal::Size`](super::Refusal::Size) for a radius, the height, or a wall (`outer` less the larger hole
/// radius) not above the document's resolution, and for hole radii not more than the
/// resolution apart (a cylinder's hole, not a cone's).
pub fn countersink(
    frame: &Frame,
    radii: [Length; 2],
    height: Length,
    outer: Length,
    doc: &Document,
) -> Result<Made<CountersinkFaces>, MakeError> {
    let floor = doc.resolution().zone();
    let r0 = error::size(Dimension::BaseRadius, radii[0], floor)?;
    let r1 = error::size(Dimension::TopRadius, radii[1], floor)?;
    let h = error::size(Dimension::Height, height, floor)?;
    let big = error::size(Dimension::Radius, outer, floor)?;
    error::size(Dimension::Radius, Length::from_mm(big - r0.max(r1)), floor)?;
    // The radii must differ by more than the resolution: equal ones are a cylinder's hole.
    error::size(
        Dimension::TopRadius,
        Length::from_mm((r1 - r0).abs()),
        floor,
    )?;
    let mut asm = Assembly::new(doc)?;
    let lifted = rim(frame, h, 1.0)?;
    let (low, b) = asm.circle(*frame, r0)?;
    let (high, t) = asm.circle(lifted, r1)?;
    let (seam, up) = asm.line(b, t)?;
    let (out_low, ob) = asm.circle(*frame, big)?;
    let (out_high, ot) = asm.circle(lifted, big)?;
    let (out_seam, out_up) = asm.line(ob, ot)?;
    // The seat: on the cone with its axis turned down (`v` runs down the frame's z, so the
    // slope is negated and the normal points at the axis), counter-clockwise in uv.
    let seat = asm.face(
        Surface::Cone(Cone::new(
            *frame,
            Length::from_mm(r0),
            -fmath::atan((r1 - r0) / h),
            Sense::Reversed,
        )?),
        &[vec![
            (high, Sense::Forward),
            (seam, up.reversed()),
            (low, Sense::Reversed),
            (seam, up),
        ]],
    )?;
    let outside = asm.face(
        Surface::Cylinder(Cylinder::new(*frame, Length::from_mm(big), Sense::Forward)?),
        &[vec![
            (out_low, Sense::Forward),
            (out_seam, out_up),
            (out_high, Sense::Reversed),
            (out_seam, out_up.reversed()),
        ]],
    )?;
    let top = asm.face(
        Surface::Plane(Plane::new(lifted)),
        &[
            vec![(out_high, Sense::Forward)],
            vec![(high, Sense::Reversed)],
        ],
    )?;
    let bottom = asm.face(
        Surface::Plane(Plane::new(rim(frame, 0.0, -1.0)?)),
        &[
            vec![(out_low, Sense::Reversed)],
            vec![(low, Sense::Forward)],
        ],
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: CountersinkFaces {
            seat,
            top,
            bottom,
            outside,
        },
    })
}
