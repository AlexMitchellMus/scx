// Written for solidcorex. Apache-2.0.
//! The typed refusals of the residuals and of [`Grad`](crate::Grad) seeding.

use core::fmt;

/// An operand configuration at which a residual (or its derivative) has no limit. Each is
/// decided exactly on the operands' values, never by a tolerance.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Degenerate {
    /// A line's two points are equal: it has no direction.
    CoincidentLinePoints,
    /// A circle's three points are collinear (or two coincide): no circle passes through
    /// them. Decided by the exact orientation of the three points in the three coordinate
    /// planes.
    CollinearCirclePoints,
    /// A vector to be made unit, or a length to weight by, is zero.
    ZeroVector,
    /// A line runs exactly along a plane's normal: its angle to the plane is a right angle,
    /// at which the angle has no derivative (in a ring that carries derivatives).
    RunAlongNormal,
    /// A point lies on a circle's axis: its distance from the circle's centre in the plane
    /// is zero, at which the distance has no derivative (in a ring that carries
    /// derivatives). Decided on the evaluated in-plane offset.
    PointOnCircleAxis,
    /// The second line of an angle points exactly opposite the turn asked of it: the angle's
    /// row (a half-angle tangent) has a pole there.
    OppositeAngle,
    /// A line whose direction a constraint sets is shorter than the zone where the solve
    /// stopped: its direction is not resolved, and the turn asked of it could not be made.
    ShortLine,
}

impl fmt::Display for Degenerate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::CoincidentLinePoints => "the line's two points coincide",
            Self::CollinearCirclePoints => "the circle's three points are collinear",
            Self::ZeroVector => "the vector is zero",
            Self::RunAlongNormal => "the line runs along the plane's normal",
            Self::PointOnCircleAxis => "the point lies on the circle's axis",
            Self::OppositeAngle => "the second line points opposite the angle asked",
            Self::ShortLine => "a line is shorter than the zone, so its direction is not resolved",
        })
    }
}

impl core::error::Error for Degenerate {}

/// Why a residual was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ResidualError {
    /// The operands are degenerate for this residual.
    Degenerate(Degenerate),
    /// The operands are not degenerate but the result (or a derivative) is not a finite
    /// double: it overflowed, or rounding reached a point the exact decision ruled out.
    Unrepresentable,
    /// A target angle outside the range the residual takes (`0..=pi/2` for a line-to-plane
    /// angle), or not finite.
    AngleOutOfRange,
}

impl From<Degenerate> for ResidualError {
    fn from(d: Degenerate) -> Self {
        Self::Degenerate(d)
    }
}

impl fmt::Display for ResidualError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Degenerate(d) => write!(f, "degenerate operands: {d}"),
            Self::Unrepresentable => f.write_str("the residual is not a finite double"),
            Self::AngleOutOfRange => f.write_str("the target angle is out of range"),
        }
    }
}

impl core::error::Error for ResidualError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Degenerate(d) => Some(d),
            Self::Unrepresentable | Self::AngleOutOfRange => None,
        }
    }
}

/// A [`Grad::seed`](crate::Grad::seed) index past the gradient's width.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SeedOutOfRange {
    /// The index asked for.
    pub index: usize,
    /// The gradient's width `N`.
    pub width: usize,
}

impl fmt::Display for SeedOutOfRange {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "variable {} is past the gradient's {} variables",
            self.index, self.width
        )
    }
}

impl core::error::Error for SeedOutOfRange {}
