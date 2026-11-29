// Written for solidcorex. Apache-2.0.
//! [`torus_seat`]: the lower half of a thick torus shell, the seat a torus of its inner tube
//! rests in (the closed-form truth of `flush_contact`'s torus case, research 74 §48c). Four
//! faces: the seat (the concave lower half of the inner tube), the outside (the convex lower
//! half of the outer tube) and the two planar annuli at the frame's `z = 0` between them.
//! Each tube's loop runs round its two equators and its seam meridian at the frame's x axis.

use std::f64::consts::PI;

use scx_brep::{Document, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Plane, Surface, Torus};

use super::Made;
use super::assembly::Assembly;
use super::error::{self, Defect, Dimension, MakeError};

/// The faces of a [`torus_seat`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TorusSeatFaces {
    /// The concave lower half of the inner tube.
    pub seat: FaceId,
    /// The convex lower half of the outer tube.
    pub outside: FaceId,
    /// The annulus at `z = 0` inside the tube's ring, nearer the axis.
    pub inner_rim: FaceId,
    /// The annulus at `z = 0` outside the tube's ring.
    pub outer_rim: FaceId,
}

/// The region below `frame`'s `z = 0` between the tori about its z axis of major radius
/// `major` and minor radii `minors[0]` (the seat) and `minors[1]` (the outside).
///
/// # Errors
///
/// [`MakeError::Refused`] for a radius, the wall (`minors[1] - minors[0]`) or the gap the
/// outer tube leaves at the axis (`major - minors[1]`) not above the document's resolution.
pub fn torus_seat(
    frame: &Frame,
    major: Length,
    minors: [Length; 2],
    doc: &Document,
) -> Result<Made<TorusSeatFaces>, MakeError> {
    let floor = doc.resolution().zone();
    let big = error::size(Dimension::Major, major, floor)?;
    let r = error::size(Dimension::Minor, minors[0], floor)?;
    let r2 = error::size(Dimension::Minor, minors[1], floor)?;
    error::size(Dimension::Minor, Length::from_mm(r2 - r), floor)?;
    error::size(Dimension::Major, Length::from_mm(big - r2), floor)?;
    let (o, x, y) = (frame.origin(), *frame.x(), *frame.y());
    let mut asm = Assembly::new(doc)?;
    // The equators, counter-clockwise about z from their vertices on the x axis.
    let (out_r, v_out_r) = asm.circle(*frame, big + r)?;
    let (in_r, v_in_r) = asm.circle(*frame, big - r)?;
    let (out_r2, v_out_r2) = asm.circle(*frame, big + r2)?;
    let (in_r2, v_in_r2) = asm.circle(*frame, big - r2)?;
    // Each tube's meridian at the x axis, from its outer equator down through its lowest
    // point to its inner one.
    let meridian_plane =
        Frame::new(o + x * big, y, x).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let half = Extent1d::new(0.0, PI).ok_or(MakeError::Defect(Defect::Interval))?;
    let mut meridian = |radius: f64, ends| -> Result<_, MakeError> {
        asm.edge(
            Curve::Circle(Circle::new(
                meridian_plane,
                Length::from_mm(radius),
                Sense::Forward,
            )?),
            half,
            ends,
        )
    };
    let m_r = meridian(r, [v_out_r, v_in_r])?;
    let m_r2 = meridian(r2, [v_out_r2, v_in_r2])?;
    // The seat: on the torus with its axis turned down (`v` runs from the outer equator down
    // the frame's z, so the normal points at the tube's centre), counter-clockwise in uv
    // over `v` in `[0, 1/2]`.
    let seat = asm.face(
        Surface::Torus(Torus::new(
            *frame,
            Length::from_mm(big),
            Length::from_mm(r),
            Sense::Reversed,
        )?),
        &[vec![
            (out_r, Sense::Forward),
            (m_r, Sense::Forward),
            (in_r, Sense::Reversed),
            (m_r, Sense::Reversed),
        ]],
    )?;
    // The outside: `v` in `[1/2, 1]`, from the inner equator under the tube to the outer.
    let outside = asm.face(
        Surface::Torus(Torus::new(
            *frame,
            Length::from_mm(big),
            Length::from_mm(r2),
            Sense::Forward,
        )?),
        &[vec![
            (in_r2, Sense::Forward),
            (m_r2, Sense::Reversed),
            (out_r2, Sense::Reversed),
            (m_r2, Sense::Forward),
        ]],
    )?;
    let inner_rim = asm.face(
        Surface::Plane(Plane::new(*frame)),
        &[vec![(in_r, Sense::Forward)], vec![(in_r2, Sense::Reversed)]],
    )?;
    let outer_rim = asm.face(
        Surface::Plane(Plane::new(*frame)),
        &[
            vec![(out_r2, Sense::Forward)],
            vec![(out_r, Sense::Reversed)],
        ],
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: TorusSeatFaces {
            seat,
            outside,
            inner_rim,
            outer_rim,
        },
    })
}
