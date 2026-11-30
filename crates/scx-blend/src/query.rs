// Written for solidcorex. Apache-2.0.
//! Reads of a body a blend is asked on (row `BL18`): `&Brep` in, no copy, nothing kept.
//!
//! [`edge_faces_along`] tells which of an edge's two faces a direction points out of, the
//! face a one-sided chamfer measures along when the caller gives a direction instead of a
//! face.

use scx_brep::{Brep, EdgeId, FaceId, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;

use crate::TraceError;
use crate::chain::{curve_of, read};

/// The two faces of `edge`, each with its outward unit normal at the edge's middle dotted
/// with `dir`: the larger number is the face `dir` points out of more. The faces are in the
/// edge's fin order. The work is two foot inversions.
///
/// # Errors
///
/// [`TraceError::NoEdge`], [`TraceError::Collapsed`] and [`TraceError::NotTwoFaces`] for an
/// edge with no curve or not between two faces, [`TraceError::NoFoot`] where a face's
/// normal is not found, [`TraceError::Exhausted`] and [`TraceError::Stopped`].
pub fn edge_faces_along(
    body: &Brep,
    edge: EdgeId,
    dir: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[(FaceId, f64); 2], TraceError> {
    let (_, [a, b]) = curve_of(body, edge)?;
    let r = read(body, edge, 0.5 * (a + b), budget, stop)?;
    let mut out = [(r.faces[0], 0.0), (r.faces[1], 0.0)];
    for (slot, n) in out.iter_mut().zip(r.n) {
        let face = body.face(slot.0).ok_or(TraceError::NotTwoFaces { edge })?;
        // the natural normal points out of the material where the material is behind it
        let solid_front = face.shell(FaceSide::Front).region().is_solid();
        let out_n = if solid_front { -n } else { n };
        slot.1 = out_n.dot(dir);
    }
    Ok(out)
}
