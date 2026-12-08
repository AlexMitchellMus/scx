// Written for solidcorex. Apache-2.0.
//! The faces a toe runs on onto past a split of its face (the pin's `bead_end::continuing_faces`,
//! `held_on_any` and `FootBlend::onward`, #27211 and #27303): the other pieces of a face split
//! by an imprint or a seam, or of a plate made of two faces. A toe off its own face but on one
//! of them holds, as on a plate in one face; a toe past every piece does not.
//!
//! The pieces are the faces [`scx_bodyq::faces_on_one_surface`] grows from the face across
//! its edges (one surface, the outward side continuing), less those it reaches only by its
//! sampled drop grid: the pin takes a face on only for one definition, or for two planes one
//! within the resolution, and both are certified there. The pin's `RUN_FACES` cap (64 faces)
//! is the caller's budget here, and its `reaching_support` (a split plane's domain grown over
//! the pieces) is not needed: a plane's domain is unbounded in scx.

use scx_bodyq::BodyqError;
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::vector3d::Point3;

use crate::error::{BeadDefect, BeadError};

/// A body query's error on a face the weld already holds: its budget and stop as the weld's,
/// anything else a defect (the face and the point are the weld's own).
pub(crate) fn of_bodyq(e: BodyqError) -> BeadError {
    match e {
        BodyqError::Exhausted { limit } => BeadError::Exhausted(Exhausted { limit }),
        BodyqError::Cancelled => BeadError::Stopped,
        _ => BeadError::Defect(BeadDefect::Station),
    }
}

/// The faces of `body` a toe on `face` may run on onto (the module docs), `face` not among
/// them, in the order they are reached. `body` is only read.
///
/// # Errors
///
/// Budget and stop; a defect where the growth refuses a face of the body.
pub(crate) fn onward(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, BeadError> {
    let grown =
        scx_bodyq::faces_on_one_surface(body, &[face], &[], budget, stop).map_err(of_bodyq)?;
    Ok(grown
        .faces
        .into_iter()
        .filter(|&f| f != face && !grown.sampled.contains(&f))
        .collect())
}

/// Whether `p` lies on one of `faces` of `body`, its boundary included
/// ([`scx_bodyq::face_contains`]: within coincidence of its surface and inside its loops, or
/// on one of its edges), the pin's `held_on_any`.
///
/// # Errors
///
/// Budget and stop; a defect where the query refuses the face or the point.
pub(crate) fn held_on_any(
    body: &Brep,
    faces: &[FaceId],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BeadError> {
    for &g in faces {
        if scx_bodyq::face_contains(body, g, p, budget, stop).map_err(of_bodyq)? {
            return Ok(true);
        }
    }
    Ok(false)
}
