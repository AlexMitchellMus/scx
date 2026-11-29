// Written for solidcorex. Apache-2.0.
//! [`LocalError`]: why a local operation did not finish, in 01 §5.1's shape (research 78 §2.6).
//!
//! A cause's kind is computed from its variant, never stored. No variant carries a solver
//! status number.

use core::fmt;

use scx_brep::{Absent, EdgeId, FaceId, FinishCause, TableFull};
use scx_make::MakeError;
use scx_num::error::ErrorKind;

use crate::untrim::LoopId;

/// Why a local operation did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalError {
    /// The input is not one the operation takes; the caller can change it.
    Refused(LocalRefusal),
    /// The input is valid and this build cannot do it yet.
    Unsupported(LocalCause),
    /// A stage of the operation failed its own exact postcondition: a bug.
    Defect(LocalDefect),
}

/// Why the input was refused. Each is checkable before the call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LocalRefusal {
    /// The body was finished under another resolution than the operation's document.
    OtherDocument,
    /// No face was named.
    NoFaces,
    /// Every face of the body was named: nothing would be left.
    EveryFace,
    /// The body has no such face.
    NoFace(FaceId),
    /// The loop is not an inner loop of the face (the outer loop, or past the last).
    NotAHole {
        /// The face.
        face: FaceId,
        /// The loop.
        hole: LoopId,
    },
    /// The face has no outer loop that bounds its region, so there is nothing to put back.
    NoOuterLoop(FaceId),
    /// The holes named leave the face as it is and no outer boundary was asked for.
    NothingToUntrim(FaceId),
}

/// Valid input this build cannot do.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalCause {
    /// The body has a wire edge or a lone vertex, which a sheet made of the remaining faces
    /// would have to keep in a shell of its own.
    WireOrVertex,
    /// The face's natural boundary cannot be made (its surface's own box is past what a
    /// face constructor takes: a period, a seam, a collapsed side).
    Boundary(MakeError),
    /// No box of the face's uv could be found to put the outer loop back on.
    NoUvBox(FaceId),
    /// The face is a sheet's and its outer boundary is shared with another face, so
    /// replacing it would tear the sheet.
    SharedBoundary {
        /// The face.
        face: FaceId,
        /// An edge of its outer loop that another face uses.
        edge: EdgeId,
    },
}

/// A fault of the operation itself, detected.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalDefect {
    /// A table ran out of ids.
    Full(TableFull),
    /// The draft holds no entity the operation just read from the body.
    Absent(Absent),
    /// The natural boundary's constructor failed on a surface and box it was given.
    Make(MakeError),
    /// The made boundary is not one face of one loop.
    Boundary,
    /// `Draft::finish` refused the result.
    Finish(FinishCause),
}

impl LocalError {
    /// The kind: [`ErrorKind::Refused`], [`ErrorKind::Unsupported`] or [`ErrorKind::Defect`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }
}

impl From<TableFull> for LocalError {
    fn from(e: TableFull) -> Self {
        Self::Defect(LocalDefect::Full(e))
    }
}

impl From<Absent> for LocalError {
    fn from(e: Absent) -> Self {
        Self::Defect(LocalDefect::Absent(e))
    }
}

impl fmt::Display for LocalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(LocalRefusal::OtherDocument) => {
                f.write_str("the body was finished under another document's resolution")
            }
            Self::Refused(LocalRefusal::NoFaces) => f.write_str("no face named"),
            Self::Refused(LocalRefusal::EveryFace) => {
                f.write_str("every face of the body named: nothing would be left")
            }
            Self::Refused(LocalRefusal::NoFace(face)) => {
                write!(f, "{face}: not a face of the body")
            }
            Self::Refused(LocalRefusal::NotAHole { face, hole }) => {
                write!(f, "{face}: loop {} is not an inner loop", hole.index())
            }
            Self::Refused(LocalRefusal::NoOuterLoop(face)) => {
                write!(f, "{face}: no outer loop bounds its region")
            }
            Self::Refused(LocalRefusal::NothingToUntrim(face)) => {
                write!(
                    f,
                    "{face}: the holes named change nothing and no outer boundary was asked for"
                )
            }
            Self::Unsupported(LocalCause::WireOrVertex) => {
                f.write_str("the body has a wire edge or a lone vertex")
            }
            Self::Unsupported(LocalCause::Boundary(e)) => {
                write!(f, "the face's natural boundary is not made: {}", e.name())
            }
            Self::Unsupported(LocalCause::NoUvBox(face)) => write!(f, "{face}: no box of its uv"),
            Self::Unsupported(LocalCause::SharedBoundary { face, edge }) => {
                write!(
                    f,
                    "{face}: its outer boundary edge {edge} is shared with another face"
                )
            }
            Self::Defect(d) => write!(f, "defect: {d:?}"),
        }
    }
}

impl core::error::Error for LocalError {}
