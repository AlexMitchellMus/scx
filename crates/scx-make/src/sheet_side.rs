// Written for solidcorex. Apache-2.0.
// After SolidCraft's kernel crate at the pin (303f928276): `surfaces.rs` `faced_by_curves` and
// `faced_at_section`.
// Changes: the faces are judged by `scx_bodyq::faces_against` (the pin's `Query::faces_against`
// without its `accept` length: coincidence is the body's own) and turned by
// `Draft::turn_over` (the pin's `Parts::of` with the turned flags), keeping every face id.
// Errors are typed.
//! The side of a sheet (KC-21): [`face_by_profile`] turns the faces of a sheet swept or lofted
//! from a planar profile so that each faces the side its curve gives it, the curve's direction
//! crossed with the profile plane's normal, as an extruded sheet's walls face. A closed profile's
//! direction is counted counter-clockwise about the normal, so the walls face out of the region
//! it bounds whichever way round it was drawn; an open one's is the way it runs.
//!
//! `scx_offset::thicken` and the sheet blends read a sheet's side from its faces, so the side
//! is part of the result: SolidCraft gives an uncapped revolve and an uncapped loft this side.
//! scx's makers give each wall the side its segment's direction gives it as the profile was
//! drawn (a revolve), or as the loft's sections run (a loft), which differs from it for a
//! profile drawn clockwise or sections given last first.
//!
//! Each segment is sampled at its middle (its parameter's, [`Segment::point_at`]`(0.5)`), and
//! the faces through each sample vote ([`scx_bodyq::faces_against`]); a face no sample lies on
//! keeps its side, and a body with a solid region (a closed shell) is left as it is.

use core::fmt;

use scx_brep::op::Cx;
use scx_brep::{Brep, FinishCause, ReverseError};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Segment};

/// Why [`face_by_profile`] gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SideError {
    /// The faces could not be judged.
    Query(scx_bodyq::BodyqError),
    /// A face to turn is not a sheet face, or its edges or pcurves could not follow.
    Turn(ReverseError),
    /// The turned draft is not a body: our bug.
    Finish(FinishCause),
}

impl SideError {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Query(e) => e.kind(),
            Self::Turn(e) => e.kind(),
            Self::Finish(e) => e.kind(),
        }
    }

    /// A short stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Query(e) => e.name(),
            Self::Turn(e) => e.name(),
            Self::Finish(_) => "finish",
        }
    }
}

impl fmt::Display for SideError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Query(e) => write!(f, "the sheet's faces could not be judged: {e}"),
            Self::Turn(e) => write!(f, "the sheet's faces could not be turned: {e}"),
            Self::Finish(e) => write!(f, "the turned sheet is not a body: {e}"),
        }
    }
}

impl core::error::Error for SideError {}

/// `body`, a sheet swept or lofted from `profile` drawn in `frame`'s `x, y` plane (where it
/// lies on the sheet: a revolve's frame turned to the revolve's start, see [`turned_about_y`]),
/// with each face turned over where it faces against the side its curves give it
/// ([module](self)). Face ids are kept; a turned face's surface is reversed.
///
/// # Errors
///
/// [`SideError`]: a refusal of the faces' judgement
/// (budget, stop), or a face to turn that is not a sheet face.
pub fn face_by_profile(
    body: &Brep,
    frame: &Frame,
    profile: &Polycurve,
    cx: &mut Cx<'_>,
) -> Result<Brep, SideError> {
    if body.regions().any(scx_brep::Region::is_solid) {
        return Ok(body.clone());
    }
    let backwards = profile.closed() && profile.signed_area() < 0.0;
    let samples: Vec<(Point3, Vec3)> = profile
        .segments()
        .iter()
        .map(|s| sample(frame, s, backwards))
        .collect();
    let mut budget = cx.budget();
    let against =
        scx_bodyq::faces_against(body, frame.z().as_vec(), &samples, &mut budget, cx.stop)
            .map_err(SideError::Query)?;
    if against.is_empty() {
        return Ok(body.clone());
    }
    let mut draft = body.clone().edit();
    draft.turn_over(cx.doc, &against).map_err(SideError::Turn)?;
    let (turned, _) = draft
        .finish(cx.doc)
        .map_err(|u| SideError::Finish(u.cause))?;
    Ok(turned)
}

/// The segment's middle in space and its direction there, turned for a `backwards` loop.
fn sample(frame: &Frame, s: &Segment, backwards: bool) -> (Point3, Vec3) {
    let (p, d) = (s.point_at(0.5), s.derivative_at(0.5));
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let along = x * d.x + y * d.y;
    (
        frame.origin() + x * p.x + y * p.y,
        if backwards { -along } else { along },
    )
}

/// `frame` turned by `angle` (radians, right-handed) about its own y axis through its origin:
/// where a revolve about that axis carries the profile at the start angle of a partial turn.
/// `None` for an angle that is not finite.
#[must_use]
pub fn turned_about_y(frame: &Frame, angle: f64) -> Option<Frame> {
    let (s, c) = scx_num::fmath::sin_cos(angle);
    let (x, z) = (frame.x().as_vec(), frame.z().as_vec());
    // about y: x -> x cos - z sin, z -> x sin + z cos
    let nx = x * c - z * s;
    let nz = x * s + z * c;
    Frame::new(frame.origin(), nz, nx)
}
