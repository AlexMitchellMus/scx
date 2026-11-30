// Written for solidcorex. Apache-2.0.
//! Part 42 curves and surfaces, as `scx-p21` holds them, into the kernel's kinds: the STEP
//! build's own conversion, public for another front end whose carriers are the same (scx-cadir's
//! neutral model, research 86 CD2), so a body read from either source is made of the same
//! geometry: the same quadric recognition within the allowance, the same swept and offset
//! closed forms, a cone kept a cone, and the same typed refusals.
//!
//! Values are in millimetres (the p21 reader scales a file's lengths before this step). An
//! entity that is not made is a [`BuildError::Pending`] (a kind a later task reads) or a
//! [`BuildError::Geometry`] (numbers that do not make the kind), naming the caller's `entity`.

use scx_curve::Curve;
use scx_num::units::Length;
use scx_p21::part42::geom;
use scx_surface::Surface;

use crate::BuildError;
pub use crate::geom::Recognize;

/// The curve `c` is, named `entity` in an error.
///
/// # Errors
///
/// [`BuildError::Pending`] for a kind a later task reads; [`BuildError::Geometry`] where the
/// numbers do not make the kind.
pub fn curve(entity: u64, c: &geom::Curve) -> Result<Curve, BuildError> {
    crate::geom::curve(c).map_err(|n| n.at(entity))
}

/// The surface `s` is, and where it is built as another kind than written (a B-spline proved a
/// quadric within `rec.accuracy`), the proved deviation from the written one; named `entity`
/// in an error.
///
/// # Errors
///
/// As [`curve`].
pub fn surface(
    entity: u64,
    s: &geom::Surface,
    rec: &mut Recognize<'_>,
) -> Result<(Surface, Option<Length>), BuildError> {
    crate::geom::surface(s, rec).map_err(|n| n.at(entity))
}
