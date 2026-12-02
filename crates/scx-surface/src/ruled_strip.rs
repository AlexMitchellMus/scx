// Written for solidcorex. Apache-2.0.
//! The numbers a ruled strip along a chain of edges is checked and refined by, for the law
//! extension (a strip leaving the edges at a constant angle to their surface) and the ruled
//! surface it is built as (the pin's `surface/ruled_strip`, #22629). Each strip has an edge (its
//! base curve) and a far edge, with one parameter between them, joined by straight rulings.
//!
//! - The angle: the law extension's angle to the surface, at most [`ANGLE_LIMIT`] either way,
//!   as the angle from the surface's normal a ruled surface takes ([`ruling_angle`]).
//! - Folding: where the far edge runs against the edge (or stands still), the rulings between
//!   have crossed and the strip overlaps itself ([`folds`], [`strip_folds`] at
//!   [`FOLD_SAMPLES`] parameters).
//! - Closeness: a free far edge is fitted to its rulings' ends; it strays when it passes more
//!   than a tolerance ([`far_tolerance`]) from them at any of [`STRAY_SAMPLES`] parameters
//!   ([`strays`]; sampled only, no whole-span bound). The edge's spans are then halved
//!   (`scx_nurbs::KnotVector::span_midpoints`), at most [`MAX_HALVINGS`] times.
//! - A straight strip whose corners leave no length along its edge ([`cut_away`]).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `ruling_angle -> Option<f64>` | [`ruling_angle`]: `Result`, [`StripError::AngleOutOfRange`] |
//! | `strip_folds`, `strays -> Option<bool>` (`None` for a point not evaluated, a distance or a tolerance that is not a number) | `Result<bool, `[`StripError`]`>`: [`StripError::NotEvaluated`], [`StripError::NotANumber`] |
//! | `sqrt`-free plain `f64` vectors | [`Vec3`] |
//! | `FAR_TOLERANCE`, `STRAY_SAMPLES` and the others | the same numbers |
//!
//! No recursion. What [`strays`] guarantees is the samples only: a far edge that leaves the
//! tolerance and comes back between two of them is not caught (the pin's known limit, kept:
//! the rulings' ends move at a rate that needs the face's curvature, which this is not given).

use scx_num::vector3d::Vec3;

/// The largest law-extension angle (radians, either way) short of a right angle: at 90 degrees
/// the strip would stand along the surface's normal, no longer an extension of it.
pub const ANGLE_LIMIT: f64 = core::f64::consts::FRAC_PI_2 - 1e-6;

/// How near its rulings' ends a law strip's far edge passes, in parts of the body's size and the
/// strip's length together ([`far_tolerance`]).
pub const FAR_TOLERANCE: f64 = 1e-5;

/// Parameters along a strip, ends included, where [`strip_folds`] compares its far edge with its
/// edge.
pub const FOLD_SAMPLES: usize = 64;

/// Parameters along a free strip, ends included, where [`strays`] measures its far edge against
/// its rulings' ends.
pub const STRAY_SAMPLES: usize = 64;

/// Most rounds of halving a free strip's spans while its far edge strays.
pub const MAX_HALVINGS: usize = 6;

/// Why a strip check has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StripError {
    /// The angle is not finite or lies past [`ANGLE_LIMIT`] either way.
    AngleOutOfRange,
    /// The strip could not be evaluated at a sample.
    NotEvaluated,
    /// A distance or the tolerance is not a number (the tolerance must be finite and not
    /// negative): nothing is accepted that was not measured.
    NotANumber,
}

/// The angle from the surface's normal, turned away from the face, that a ruled surface takes
/// for a law extension at `angle` to the surface (0: tangent to it, positive toward the side the
/// face's normal points to): `pi/2 - angle`.
///
/// # Errors
///
/// [`StripError::AngleOutOfRange`] for an angle that is not finite or lies past `+-`[`ANGLE_LIMIT`].
pub fn ruling_angle(angle: f64) -> Result<f64, StripError> {
    if angle.is_finite() && angle.abs() <= ANGLE_LIMIT {
        Ok(core::f64::consts::FRAC_PI_2 - angle)
    } else {
        Err(StripError::AngleOutOfRange)
    }
}

/// How near its rulings' ends the far edge of a law strip `length` long, on a body of `size`,
/// must pass: [`FAR_TOLERANCE`] of the two together.
#[must_use]
pub fn far_tolerance(size: f64, length: f64) -> f64 {
    FAR_TOLERANCE * (size + length)
}

/// Whether a strip folds where its edge runs along `along` and its far edge, at the same
/// parameter, along `far`: the far edge does not run forward with the edge (its tangent's
/// component along the edge's is not positive, past rounding), so the rulings there have
/// crossed. A tangent that is not a number folds.
#[must_use]
pub fn folds(along: Vec3, far: Vec3) -> bool {
    let ahead = far.dot(along).partial_cmp(&(1e-9 * along.dot(along)));
    ahead != Some(core::cmp::Ordering::Greater)
}

/// Whether a strip folds anywhere at [`FOLD_SAMPLES`] + 1 parameters `f` from 0 to 1, `at(f)`
/// giving its edge's and its far edge's tangents there ([`folds`]).
///
/// # Errors
///
/// [`StripError::NotEvaluated`] where `at` cannot evaluate one.
pub fn strip_folds(mut at: impl FnMut(f64) -> Option<(Vec3, Vec3)>) -> Result<bool, StripError> {
    for i in 0..=FOLD_SAMPLES {
        let (along, far) = at(i as f64 / FOLD_SAMPLES as f64).ok_or(StripError::NotEvaluated)?;
        if folds(along, far) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a far edge strays more than `tol` from its rulings' ends at any of
/// [`STRAY_SAMPLES`] + 1 parameters `f` from 0 to 1, `at(f)` giving the far edge's point and the
/// ruling's end there. `Ok(false)` guarantees the far edge lies within `tol` of the ruling's end
/// at each sample, every distance measured finite; between two samples nothing is measured.
///
/// # Errors
///
/// [`StripError::NotEvaluated`] where `at` cannot evaluate one; [`StripError::NotANumber`] for a
/// distance that is not finite, or a tolerance that is not finite and not negative.
pub fn strays(
    tol: f64,
    mut at: impl FnMut(f64) -> Option<(Vec3, Vec3)>,
) -> Result<bool, StripError> {
    if !(tol.is_finite() && tol >= 0.0) {
        return Err(StripError::NotANumber);
    }
    for i in 0..=STRAY_SAMPLES {
        let (far, end) = at(i as f64 / STRAY_SAMPLES as f64).ok_or(StripError::NotEvaluated)?;
        let off = (far - end).length();
        if !off.is_finite() {
            return Err(StripError::NotANumber);
        }
        if off > tol {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The next, shorter length tried for a strip up to a target while it folds: half of `length`.
#[must_use]
pub fn halved_length(length: f64) -> f64 {
    0.5 * length
}

/// The length halfway between a strip `lo` long that the target missed and one `hi` long that
/// folded, tried next; halved first, so lengths near the largest finite number do not overflow.
#[must_use]
pub fn length_between(lo: f64, hi: f64) -> f64 {
    0.5 * lo + 0.5 * hi
}

/// Whether a straight strip's far edge, from corner to corner (`step`), leaves no more than
/// `eps` along its edge's direction `direction`: the corners have cut the strip away.
#[must_use]
pub fn cut_away(step: Vec3, direction: Vec3, eps: f64) -> bool {
    step.dot(direction) <= eps
}
