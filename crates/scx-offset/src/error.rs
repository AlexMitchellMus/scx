// Written for solidcorex. Apache-2.0.
//! Why a face or surface has no offset (research 80 §6c.3: a collapse is named, with the
//! size the offset would have and the distance at which it reaches zero).

use core::fmt;

use scx_brep::FaceId;
use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;
use scx_surface::OffsetError;

/// What collapsed ([`OffsetSurfaceError::Collapses`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Part {
    /// A cylinder's or sphere's radius reached zero or less.
    Radius,
    /// A torus's minor radius reached zero or less.
    Tube,
    /// A cone face's least radius went below zero: the face reaches past the offset's apex.
    Apex,
    /// A circular round's radius reached zero or less (research 80 `OF1`).
    Round,
    /// The offset passed a radius of curvature of the surface: it folds (77 `PK2`'s check).
    Fold {
        /// Where the fold was found, in the source's uv.
        at: Point2,
    },
}

/// Why a surface has no offset by a distance ([`crate::offset_surface`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OffsetSurfaceError {
    /// The distance is not finite.
    NotFinite {
        /// The value.
        value: f64,
    },
    /// The offset collapses: a size reaches zero or less over the face, or it folds.
    Collapses {
        /// What collapsed.
        part: Part,
        /// The size the offset would have, zero or below: the radius, the minor radius, a
        /// cone face's least radius, the round's radius, or the radius of curvature less the
        /// distance.
        radius: f64,
        /// The signed distance (along the natural normal) at which that size is zero: an
        /// offset of this distance or beyond collapses, and one short of it does not.
        at: f64,
    },
    /// A torus's minor radius would exceed its major: a spindle torus, no kind here.
    Spindle {
        /// The major radius.
        major: f64,
        /// The minor radius the offset would have.
        minor: f64,
    },
    /// A NURBS or procedural surface's offset needs a box of its uv and none was given (the
    /// face's region is unbounded or its pcurves cannot be enclosed).
    NoBox,
    /// The stop flag was set while a round's net was built again.
    Stopped,
    /// The surface's offset failed otherwise ([`scx_surface::Surface::offset`]: an overflow,
    /// a fit's refusal, a nesting limit, the budget or the stop). A context frame: the cause
    /// through [`std::error::Error::source`].
    Surface(OffsetError),
}

impl OffsetSurfaceError {
    /// The cause's kind: [`ErrorKind::Unsupported`] for the spindle, [`ErrorKind::Cancelled`]
    /// for the stop, the surface's own kind for [`OffsetSurfaceError::Surface`], else
    /// [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite { .. } | Self::Collapses { .. } | Self::NoBox => ErrorKind::Refused,
            Self::Spindle { .. } => ErrorKind::Unsupported,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Surface(e) => e.kind(),
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "offset_surface_not_finite",
            Self::Collapses { .. } => "offset_surface_collapses",
            Self::Spindle { .. } => "offset_surface_spindle_torus",
            Self::NoBox => "offset_surface_no_box",
            Self::Stopped => "offset_surface_stopped",
            Self::Surface(_) => "offset_surface_failed",
        }
    }
}

impl fmt::Display for OffsetSurfaceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { value } => write!(f, "offset distance {value} is not finite"),
            Self::Collapses { part, radius, at } => write!(
                f,
                "the offset collapses ({part:?}): its size would be {radius}, zero at a \
                 distance of {at}"
            ),
            Self::Spindle { major, minor } => write!(
                f,
                "the offset's minor radius {minor} exceeds the major radius {major}: a spindle \
                 torus"
            ),
            Self::NoBox => f.write_str("the face has no bounded box in uv to offset over"),
            Self::Stopped => f.write_str("stopped"),
            Self::Surface(_) => f.write_str("the surface's offset could not be made"),
        }
    }
}

impl std::error::Error for OffsetSurfaceError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            _ => None,
        }
    }
}

/// Why faces have no offsets ([`crate::offset_surfaces`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OffsetFacesError {
    /// The face is not in the body.
    NoFace {
        /// The face.
        face: FaceId,
    },
    /// The face is asked for twice.
    Repeated {
        /// The face.
        face: FaceId,
    },
    /// The face has solid on both sides, so no side is away from the material.
    Interior {
        /// The face.
        face: FaceId,
    },
    /// The face's surface has no offset by its distance.
    Face {
        /// The face.
        face: FaceId,
        /// Why.
        cause: OffsetSurfaceError,
    },
    /// The stop flag was set between faces.
    Stopped,
}

impl OffsetFacesError {
    /// The cause's kind: the face's own for [`OffsetFacesError::Face`],
    /// [`ErrorKind::Cancelled`] for the stop, else [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoFace { .. } | Self::Repeated { .. } | Self::Interior { .. } => {
                ErrorKind::Refused
            }
            Self::Face { cause, .. } => cause.kind(),
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoFace { .. } => "offset_faces_no_face",
            Self::Repeated { .. } => "offset_faces_repeated",
            Self::Interior { .. } => "offset_faces_interior",
            Self::Face { .. } => "offset_faces_face",
            Self::Stopped => "offset_faces_stopped",
        }
    }
}

impl fmt::Display for OffsetFacesError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFace { face } => write!(f, "face {face:?} is not in the body"),
            Self::Repeated { face } => write!(f, "face {face:?} is asked for twice"),
            Self::Interior { face } => {
                write!(
                    f,
                    "face {face:?} has solid on both sides: no side to offset to"
                )
            }
            Self::Face { face, .. } => write!(f, "face {face:?} has no offset"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl std::error::Error for OffsetFacesError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Face { cause, .. } => Some(cause),
            _ => None,
        }
    }
}
