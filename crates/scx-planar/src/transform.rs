// Written for solidcorex. Apache-2.0.
//! Planar scaling and translation (research 79 DX3): a unit scale of points and scalars, chord
//! coordinates, and a uniform scale plus translation with one rounding per component (FMA).
//!
//! Ported from the pin's `prism/transform.rs` with its ordinary multiplication and FMA order
//! unchanged (the FMA is `eft::fma`, the same bits on every target).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `chord_coordinates` refusing with `SolidError::invalid_input` | [`BoundsRefusal`] with [`BoundsCause::ChordInputs`] or [`BoundsCause::ChordResult`] |
//! | points are `Vec2` | [`Point2`] (a vector for an axis) |

use scx_num::eft::fma;
use scx_num::vector2d::{Point2, Vec2};

use crate::bounds::{BoundsCause, BoundsRefusal, finite_point, positive, refuse};
use crate::recognition::Vector2;

type Result<T> = core::result::Result<T, BoundsRefusal>;

/// Scale coordinates, with no refusal policy of its own (the reader's decides).
#[must_use]
pub fn scale_point(point: Point2, scale: f64) -> Point2 {
    Point2::new(point.x * scale, point.y * scale)
}

/// Express a planar point in units of an axis-aligned chord, its nose at `x = 0`: the map
/// `((x - leading_x) / c, y / c)` with `c = trailing_x - leading_x`. The same divisor scales
/// both coordinates, so the section's aspect ratio is kept.
///
/// # Errors
///
/// [`BoundsCause::ChordInputs`] for a non-finite coordinate or a chord that is not finite and
/// above zero; [`BoundsCause::ChordResult`] for a result that is not finite.
pub fn chord_coordinates(point: Point2, leading_x: f64, trailing_x: f64) -> Result<Point2> {
    let chord = trailing_x - leading_x;
    if !point.x.is_finite()
        || !point.y.is_finite()
        || !leading_x.is_finite()
        || !trailing_x.is_finite()
        || !chord.is_finite()
        || chord <= 0.0
    {
        return Err(refuse(BoundsCause::ChordInputs));
    }
    let normalised = Point2::new((point.x - leading_x) / chord, point.y / chord);
    if !normalised.x.is_finite() || !normalised.y.is_finite() {
        return Err(refuse(BoundsCause::ChordResult));
    }
    Ok(normalised)
}

/// Scale a stored scalar with ordinary binary64 multiplication.
#[must_use]
pub fn scale_value(value: f64, scale: f64) -> f64 {
    value * scale
}

/// Transform retained source anchors with one rounding per component. The owning reader or
/// writer keeps its own validation and error order.
#[must_use]
pub fn transform_anchor(point: Point2, scale: f64, translation: Vec2) -> Point2 {
    Point2::new(
        fma(point.x, scale, translation.x),
        fma(point.y, scale, translation.y),
    )
}

/// Scale and translate with the one-rounding FMA, refusing a non-finite input or result.
///
/// # Errors
///
/// [`BoundsCause::NonFinitePoint`].
pub fn transformed_point(point: Point2, scale: f64, translation: Vec2) -> Result<Point2> {
    finite_point(point)?;
    finite_point(transform_anchor(point, scale, translation))
}

/// Scale a dimension, refusing a result that is not finite and above zero.
///
/// # Errors
///
/// [`BoundsCause::DimensionNotPositive`].
pub fn scaled_positive(value: f64, scale: f64) -> Result<f64> {
    positive(value * scale)
}

/// Scale an axis without translating it, with ordinary multiplication rounding.
///
/// # Errors
///
/// [`BoundsCause::NonFinitePoint`].
pub fn scaled_axis(axis: Vec2, scale: f64) -> Result<Vec2> {
    let scaled = Vec2::new(axis.x * scale, axis.y * scale);
    if scaled.is_finite() {
        Ok(scaled)
    } else {
        Err(refuse(BoundsCause::NonFinitePoint))
    }
}
