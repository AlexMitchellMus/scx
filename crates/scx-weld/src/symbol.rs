// Written for solidcorex. Apache-2.0.
//! Weld symbol marks on `scx-planar` types (research 86, task WE3).
//!
//! A drawing's weld symbol is built from two exact constructions that belong with the geometry:
//! the finishing contour drawn over a weld face ([`contour_mark`]: a flat line, or a
//! sixty-degree arc bulging out of or into the weld) and the depth of an equilateral V groove
//! ([`v_groove_height`]). Both are pure functions of plane vectors and sizes; conventions,
//! sizes per standard and text stay with the caller.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `weld_contour_mark(face, tangent, outward, size, contour)`, two free vectors | [`contour_mark`]`(face, `[`Facing`]`, size, contour)`: a unit tangent and a [`Side`], so the outward normal is the tangent turned a quarter turn and "not perpendicular" cannot be stated |
//! | tangent and outward of any length, taken as their directions, perpendicular within 1e-9 | [`Facing::from_directions`] checks both, once, as a typed [`SymbolError`] |
//! | `SolidError::InvalidInput` with a text reason | [`SymbolError`], each cause typed with the value that decided it |
//! | sizes as `f64` | [`Length`] |
//! | `Seg2` of the kernel's profile module | [`scx_planar::Seg2`] (`Line` or `Arc`) |

use core::f64::consts::FRAC_PI_3;
use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath::atan2;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::Seg2;

/// How far two directions may stray from a right angle (their unit vectors' dot product).
const PERPENDICULAR: f64 = 1e-9;

/// The finishing contour drawn over a weld face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WeldContour {
    /// A flat face: the mark is the straight chord.
    Flush,
    /// A face bulging out of the joint: an arc bulging along the outward normal.
    Convex,
    /// A face sunk into the joint: an arc bulging against the outward normal.
    Concave,
}

/// Which side of the face's tangent the weld leaves it on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// Outward is the tangent turned a quarter turn counter-clockwise.
    Left,
    /// Outward is the tangent turned a quarter turn clockwise.
    Right,
}

/// How a weld face runs and where it leaves: a unit tangent along the face and the side
/// outward lies on. The outward normal is exactly the tangent's quarter turn, so it is
/// perpendicular by construction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Facing {
    tangent: UnitVec2,
    side: Side,
}

/// Which input a [`SymbolError`] names.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Input {
    /// The point on the face.
    Face,
    /// The tangent direction.
    Tangent,
    /// The outward direction.
    Outward,
}

impl Input {
    /// A word for the input.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Face => "face",
            Self::Tangent => "tangent",
            Self::Outward => "outward",
        }
    }
}

/// Why a mark was not made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SymbolError {
    /// A coordinate of the point or direction is not finite.
    NotFinite {
        /// The input.
        input: Input,
    },
    /// A direction has no length to take a direction from.
    ZeroDirection {
        /// The input (tangent or outward).
        input: Input,
    },
    /// The tangent and outward directions are not at a right angle: `dot` is the dot product
    /// of their unit vectors, more than 1e-9 from 0.
    NotPerpendicular {
        /// The dot product of the unit vectors.
        dot: f64,
    },
    /// A size or width is not finite and above zero.
    Size {
        /// The value asked.
        value: Length,
    },
}

impl Facing {
    /// A face running along `tangent` with the weld on `side`.
    #[must_use]
    pub const fn new(tangent: UnitVec2, side: Side) -> Self {
        Self { tangent, side }
    }

    /// The facing of two directions given as vectors of any length but zero: each is taken
    /// as its own direction, and their handedness decides the side.
    ///
    /// # Errors
    /// [`SymbolError::NotFinite`] for a coordinate that is not finite,
    /// [`SymbolError::ZeroDirection`] for a vector with no length,
    /// [`SymbolError::NotPerpendicular`] for directions more than 1e-9 off a right angle.
    pub fn from_directions(tangent: Vec2, outward: Vec2) -> Result<Self, SymbolError> {
        let finite = |v: Vec2| v.x.is_finite() && v.y.is_finite();
        if !finite(tangent) {
            return Err(SymbolError::NotFinite {
                input: Input::Tangent,
            });
        }
        if !finite(outward) {
            return Err(SymbolError::NotFinite {
                input: Input::Outward,
            });
        }
        let unit = |v: Vec2, input| v.normalized().ok_or(SymbolError::ZeroDirection { input });
        let tangent = unit(tangent, Input::Tangent)?;
        let outward = unit(outward, Input::Outward)?;
        let dot = tangent.dot(*outward);
        if dot.abs() > PERPENDICULAR {
            return Err(SymbolError::NotPerpendicular { dot });
        }
        let turn = tangent.x * outward.y - tangent.y * outward.x;
        let side = if turn > 0.0 { Side::Left } else { Side::Right };
        Ok(Self { tangent, side })
    }

    /// The tangent along the face.
    #[must_use]
    pub const fn tangent(&self) -> UnitVec2 {
        self.tangent
    }

    /// The side the weld leaves the face on.
    #[must_use]
    pub const fn side(&self) -> Side {
        self.side
    }

    /// The outward normal: the tangent's quarter turn to the [`Side`], exactly.
    #[must_use]
    pub fn outward(&self) -> Vec2 {
        let left = self.tangent.perp().as_vec();
        match self.side {
            Side::Left => left,
            Side::Right => Vec2::new(-left.x, -left.y),
        }
    }
}

/// The contour mark over the weld face at `face`, as one segment of `scx_planar`.
///
/// `size` is the symbol's size `g`; the mark is `1.5 g` long. Its middle stands `0.5 g` off
/// the face for a flush contour; an arc has radius `1.5 g`, spans sixty degrees, and its chord
/// is that flush line, so the arc and the line meet the same two ends. A [`Seg2::Line`] for
/// [`WeldContour::Flush`], else a [`Seg2::Arc`] (angles in the arc's frame, the tangent's own
/// angle carrying any tilt of the face).
///
/// # Errors
/// [`SymbolError::NotFinite`] for a `face` that is not finite, [`SymbolError::Size`] for a
/// `size` that is not finite and above zero.
pub fn contour_mark(
    face: Point2,
    facing: Facing,
    size: Length,
    contour: WeldContour,
) -> Result<Seg2, SymbolError> {
    if !face.x.is_finite() || !face.y.is_finite() {
        return Err(SymbolError::NotFinite { input: Input::Face });
    }
    let g = positive(size)?;
    let tangent = facing.tangent.as_vec();
    let outward = facing.outward();
    // +1 when outward turns counter-clockwise from the tangent, -1 clockwise.
    let sign = match facing.side {
        Side::Left => 1.0,
        Side::Right => -1.0,
    };
    let radius = 1.5 * g;
    // The distance from an arc's centre to its chord.
    let offset = radius * 3.0_f64.sqrt() / 2.0;
    let middle = face + outward * (0.5 * g + radius - offset);
    let half = tangent * (0.75 * g);
    let (a, b) = (middle - half, middle + half);
    Ok(match contour {
        WeldContour::Flush => Seg2::Line { a, b },
        WeldContour::Convex | WeldContour::Concave => {
            let bulge = if contour == WeldContour::Convex {
                1.0
            } else {
                -1.0
            };
            // The arc starts 120 degrees from the face tangent on the side outward turns to.
            Seg2::Arc {
                centre: middle - outward * (bulge * offset),
                radius,
                start: sign * (bulge * 2.0 * FRAC_PI_3) + atan2(tangent.y, tangent.x),
                sweep: -sign * bulge * FRAC_PI_3,
            }
        }
    })
}

/// The depth of a sixty-degree (equilateral) V groove of the given opening `width`.
///
/// # Errors
/// [`SymbolError::Size`] for a `width` that is not finite and above zero.
pub fn v_groove_height(width: Length) -> Result<Length, SymbolError> {
    Ok(Length::from_mm(positive(width)? * 3.0_f64.sqrt() / 2.0))
}

fn positive(size: Length) -> Result<f64, SymbolError> {
    let mm = size.mm();
    if mm.is_finite() && mm > 0.0 {
        Ok(mm)
    } else {
        Err(SymbolError::Size { value: size })
    }
}

impl SymbolError {
    /// The kind: every cause is a refusal of the input.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "not_finite",
            Self::ZeroDirection { .. } => "zero_direction",
            Self::NotPerpendicular { .. } => "not_perpendicular",
            Self::Size { .. } => "size",
        }
    }
}

impl fmt::Display for SymbolError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { input } => write!(f, "the {} input is not finite", input.name()),
            Self::ZeroDirection { input } => write!(f, "the {} direction is zero", input.name()),
            Self::NotPerpendicular { dot } => {
                write!(f, "the directions are not perpendicular (dot {dot})")
            }
            Self::Size { value } => {
                write!(f, "the size {} mm is not finite and above zero", value.mm())
            }
        }
    }
}

impl core::error::Error for SymbolError {}
