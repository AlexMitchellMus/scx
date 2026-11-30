// Written for solidcorex. Apache-2.0.
//! Why a face or surface has no offset (research 80 §6c.3: a collapse is named, with the
//! size the offset would have and the distance at which it reaches zero).

use core::fmt;

use scx_brep::{EdgeId, FaceId};
use scx_local::LocalError;
use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;
use scx_surface::OffsetError as SurfaceOffsetError;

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
    Surface(SurfaceOffsetError),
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

/// Why a join cannot be made ([`OffsetUnsupported::Join`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum JoinWhy {
    /// [`Join::Round`](crate::Join::Round) is not built (research 80 `OF4`).
    Round,
    /// The two faces' offsets meet tangent along the edge (a blend on its support): the meet
    /// is the old edge carried along the common normal, not built (research 75 `SM6b`).
    Tangent,
    /// The pair of offset surfaces has no closed-form intersection here (`OF3n`).
    NoClosedForm,
}

/// What the offset executive does not do yet ([`OffsetError::Unsupported`]).
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum OffsetUnsupported {
    /// The edge cannot be joined by this join.
    Join {
        /// The edge; `None` where the join itself is not built.
        edge: Option<EdgeId>,
        /// Why.
        why: JoinWhy,
    },
    /// The face, or a neighbour across an edge of an asked face, is not a plane, cylinder,
    /// cone, sphere or torus: its edge meets wait on the general SSI (`OF3n`).
    Kind {
        /// The face.
        face: FaceId,
    },
    /// The offsets do not meet where the old edges and vertices can follow: an edge's ends
    /// meet or cross, a pair never meets, or a face's loops cross or two faces pass through
    /// each other. The offset changes the body's topology; resolving the crossing loops and
    /// closing the gaps by one merge is not built (`OF3a`'s open half).
    TopologyChanges {
        /// The faces where it was found, in id order.
        faces: Vec<FaceId>,
    },
}

/// Why faces of a body have no offset ([`crate::offset_faces`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OffsetError {
    /// No face was asked.
    NoFaces,
    /// The body was finished under another resolution than the operation's document.
    OtherDocument,
    /// A face's surface has no offset ([`crate::offset_surfaces`]: a face not in the body or
    /// asked twice, a face with solid on both sides, a collapse of its surface).
    Faces(OffsetFacesError),
    /// The offset leaves no solid: the faces' offsets enclose nothing. `short` is how far the
    /// deepest offset overshoots: for one inward distance `d` on every face, the largest
    /// inward distance that leaves a solid is `|d| - short` (half the least width of a
    /// block).
    Collapses {
        /// The overshoot, millimetres, zero or more.
        short: f64,
    },
    /// The offset of a body that is not convex leaves no solid: its moved faces wind round
    /// nothing (research 80 `OF3b`). How far short is not measured.
    NoSolid,
    /// Valid input this build cannot offset.
    Unsupported(OffsetUnsupported),
    /// The budget ran out before the offset's reach was decided.
    Exhausted,
    /// A stage the executive builds on failed for a reason the offset does not name (the
    /// replacement's refusal or defect). A context frame: the cause through
    /// [`std::error::Error::source`].
    Local(LocalError),
    /// The stop flag was set.
    Stopped,
}

impl OffsetError {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoFaces | Self::OtherDocument | Self::Collapses { .. } | Self::NoSolid => {
                ErrorKind::Refused
            }
            Self::Faces(e) => e.kind(),
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Exhausted => ErrorKind::Exhausted,
            Self::Local(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoFaces => "offset_no_faces",
            Self::OtherDocument => "offset_other_document",
            Self::Faces(_) => "offset_face",
            Self::Collapses { .. } => "offset_collapses",
            Self::NoSolid => "offset_no_solid",
            Self::Unsupported(OffsetUnsupported::Join { .. }) => "offset_unsupported_join",
            Self::Unsupported(OffsetUnsupported::Kind { .. }) => "offset_unsupported_kind",
            Self::Unsupported(OffsetUnsupported::TopologyChanges { .. }) => {
                "offset_unsupported_topology_change"
            }
            Self::Exhausted => "offset_exhausted",
            Self::Local(_) => "offset_local",
            Self::Stopped => "offset_stopped",
        }
    }
}

impl fmt::Display for OffsetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFaces => f.write_str("no face was asked"),
            Self::OtherDocument => f.write_str("the body belongs to another document"),
            Self::Faces(_) => f.write_str("a face has no offset"),
            Self::Collapses { short } => {
                write!(f, "the offset leaves no solid: it overshoots by {short}")
            }
            Self::NoSolid => f.write_str("the offset leaves no solid"),
            Self::Unsupported(u) => write!(f, "offset not supported: {u:?}"),
            Self::Exhausted => f.write_str("the budget ran out deciding the offset's reach"),
            Self::Local(_) => f.write_str("the faces could not be put on their offsets"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl std::error::Error for OffsetError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Faces(e) => Some(e),
            Self::Local(e) => Some(e),
            _ => None,
        }
    }
}
