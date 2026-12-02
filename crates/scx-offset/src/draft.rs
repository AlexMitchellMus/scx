// Written for solidcorex. Apache-2.0.
//! A draft whose blends follow (the pin's #23040, issue #22803): [`draft_faces`] is
//! [`scx_local::draft_faces`] with the blends on the drafted faces carried as an offset carries
//! them ([`crate::blends`]): taken off, the faces drafted, each made again on its supports'
//! new edge at its recorded size and section.
//!
//! **Why not extend them.** A blend rolled on a face's old surface lies off the drafted one: a
//! round of a cylinder's rim beside the cone the side drafts to, leaning in, has the cone pass
//! inside its torus, so no extension of the round meets the cone. The body is the one drafted
//! first and blended after. With no blend beside a drafted face, the draft is
//! [`scx_local::draft_faces`] alone, to the bit.
//!
//! **Which blends.** The faces [`crate::blends`] reads as blends (a stored blend definition, or
//! an analytic round proved by `LO6`) beside a drafted face, every one made again (a drafted
//! face moves onto a new surface, not by a distance, so no blend is offset in place). A
//! drafted face is never carried as a blend; a chain of blends is refused as an offset's is.

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_local::Drafted;
use scx_num::vector3d::UnitVec3;
use scx_surface::Plane;

use crate::blends::turned_with_blends;
use crate::error::OffsetError;

/// `body` with `faces` drafted by `angle` about their trace on `neutral` so that they pull free
/// along `pull` ([`scx_local::draft_faces`]), the blends on them following (module docs).
///
/// The work in the report is the draft's, plus the blends' removal and making again.
///
/// # Errors
///
/// [`OffsetError::Local`] for every error of [`scx_local::draft_faces`] and of taking the
/// blends off; [`OffsetError::Unsupported`] ([`crate::OffsetUnsupported::Blend`]) for a blend
/// that cannot follow (a chain, unread supports, a size not constant); [`OffsetError::Reblend`]
/// when a blend is not made again; the gate's refusals.
pub fn draft_faces(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, OffsetError> {
    let draft = |b: &Brep, cx: &mut Cx<'_>| {
        scx_local::draft_faces(b, faces, neutral, pull, angle, cx).map_err(OffsetError::Local)
    };
    // A zero angle moves nothing, and input the draft refuses is refused before any blend
    // comes off.
    if angle == 0.0 || faces.is_empty() || faces.iter().any(|&f| body.face(f).is_none()) {
        return draft(body, cx);
    }
    match turned_with_blends(body, faces, cx, draft)? {
        Some(done) => Ok(done),
        None => draft(body, cx),
    }
}
