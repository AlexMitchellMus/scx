// Written for solidcorex. Apache-2.0.
//! The offset surfaces of a body's faces, a distance per face (research 80 row OF2): the
//! step the executive (`OF3a`'s `offset_faces` with its `Join`) builds on.

use std::collections::BTreeSet;

use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::Surface;

use crate::error::{OffsetFacesError, OffsetSurfaceError};
use crate::surface::{SurfaceOffset, offset_over};

/// One face's offset.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct FaceOffset {
    /// The face.
    pub face: FaceId,
    /// The distance asked, away from the material (see [`offset_surfaces`]).
    pub distance: Length,
    /// The same distance along the surface's natural normal: `distance` where the material
    /// is behind the normal (or there is none), `-distance` where it is in front.
    pub along: Length,
    /// The face's surface offset by `along`.
    pub offset: SurfaceOffset,
}

/// The offset surface of each face in `asks`, each by its own distance, in the order asked.
///
/// A distance is measured away from the material: a positive one moves a solid's face
/// outward, growing the solid, and a negative one inward. A face with solid on one side only
/// has that direction; a sheet's face (no solid on either side) takes its natural normal,
/// `S_u x S_v`. Each surface is offset by kind over the face's box in uv (a cone's limit
/// over the face's extent, the radii it reaches)
/// ([`offset_surface`](crate::offset_surface)); the faces' edges and their neighbours are not touched.
///
/// # Errors
///
/// - [`OffsetFacesError::NoFace`] for a face not in `body`, [`OffsetFacesError::Repeated`]
///   for a face asked twice, [`OffsetFacesError::Interior`] for a face with solid on both
///   sides, all before any surface is offset;
/// - [`OffsetFacesError::Face`] with the first face's refusal, in the order asked
///   ([`offset_surface`](crate::offset_surface): a collapse, a fold, a spindle, a missing box, the budget);
/// - [`OffsetFacesError::Stopped`] when the stop is set between faces.
pub fn offset_surfaces(
    body: &Brep,
    asks: &[(FaceId, Length)],
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceOffset>, OffsetFacesError> {
    let made = offsets_by(body, asks, stop, |face, along| {
        // A cone's limit is judged on the radii the face reaches, so it reads the face's
        // extent (research 81 §45); a fit covers the enclosure, which holds every pcurve.
        let reach = || match face.surface() {
            Surface::Cone(_) => face.uv_extent(),
            _ => face.uv_box(),
        };
        offset_over(face.surface(), along, reach, aim, budget, stop)
    })?;
    Ok(made
        .into_iter()
        .map(|(face, distance, along, offset)| FaceOffset {
            face,
            distance,
            along,
            offset,
        })
        .collect())
}

/// [`offset_surfaces`]' checks and sides, each face's offset made by `make` from the face
/// and its distance along the surface's natural normal: `(face, distance, along, made)` in
/// the order asked.
pub(crate) fn offsets_by<T>(
    body: &Brep,
    asks: &[(FaceId, Length)],
    stop: &Stop,
    mut make: impl FnMut(Face<'_>, Length) -> Result<T, OffsetSurfaceError>,
) -> Result<Vec<(FaceId, Length, Length, T)>, OffsetFacesError> {
    let mut seen = BTreeSet::new();
    let mut faces = Vec::with_capacity(asks.len());
    for &(id, distance) in asks {
        let face = body.face(id).ok_or(OffsetFacesError::NoFace { face: id })?;
        if !seen.insert(id) {
            return Err(OffsetFacesError::Repeated { face: id });
        }
        let solid = |side| face.shell(side).region().is_solid();
        let along = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (true, true) => return Err(OffsetFacesError::Interior { face: id }),
            (true, false) => Length::from_mm(-distance.mm()),
            (false, _) => distance,
        };
        faces.push((face, distance, along));
    }
    let mut made = Vec::with_capacity(faces.len());
    for (face, distance, along) in faces {
        stop.check().map_err(|_| OffsetFacesError::Stopped)?;
        let id = face.id();
        let offset =
            make(face, along).map_err(|cause| OffsetFacesError::Face { face: id, cause })?;
        made.push((id, distance, along, offset));
    }
    Ok(made)
}
