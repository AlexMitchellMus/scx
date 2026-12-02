// Written for solidcorex. Apache-2.0.
//! [`LocalError`]: why a local operation did not finish, in 01 §5.1's shape (research 78 §2.6).
//!
//! One error for the crate: every operation returns it. Causes every operation can meet
//! (another document, no such face, a full table, a refused curve) are its own variants; an
//! operation's own causes are its nested enum ([`DomeRefusal`], [`ReplaceUnsupported`], ...).
//! A cause's kind is computed from its variant, never stored. No variant carries a solver
//! status number.

use core::fmt;

use scx_bodyq::BodyqError;
use scx_brep::{Absent, EdgeId, FaceId, FinishCause, PcurveWriteError, TableFull};
use scx_curve::CurveError;
use scx_make::MakeError;
use scx_num::error::ErrorKind;
use scx_nurbs_surface::net_edit::NetEditError;
use scx_surface::{OffsetError, SurfaceError};

use crate::cvs::{NetRefusal, NetUnsupported};
use crate::delete::{DeleteRefusal, DeleteUnsupported};
use crate::dome::{DomeDefect, DomeRefusal, DomeUnsupported};
use crate::draft::{DraftRefusal, DraftUnsupported};
use crate::extend::{ExtendRefusal, ExtendUnsupported};
use crate::motion::{MoveRefusal, MoveUnsupported};
use crate::replace::{ReplaceRefusal, ReplaceUnsupported};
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
    /// The caller's stop flag was set.
    Stopped,
}

/// Why the input was refused. Each is checkable before the call.
#[derive(Debug, Clone, PartialEq)]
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
    /// A face or height the dome cannot take.
    Dome(DomeRefusal),
    /// New surfaces the body cannot be closed around.
    Replace(ReplaceRefusal),
    /// Faces whose gap the neighbours cannot close.
    Delete(DeleteRefusal),
    /// Edges, a distance or a shape a sheet cannot be grown by.
    Extend(ExtendRefusal),
    /// Faces or a draft the face draft cannot take.
    Draft(DraftRefusal),
    /// A motion or faces a move cannot take.
    Move(MoveRefusal),
    /// A control-net edit's ([`crate::move_face_net`]).
    Net(NetRefusal),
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
    /// A dome this build does not make.
    Dome(DomeUnsupported),
    /// A replacement this build does not make.
    Replace(ReplaceUnsupported),
    /// A deletion this build does not heal.
    Delete(DeleteUnsupported),
    /// An extension this build does not make.
    Extend(ExtendUnsupported),
    /// Faces the face draft does not handle yet.
    Draft(DraftUnsupported),
    /// A move this build does not make.
    Move(MoveUnsupported),
    /// A control-net edit's ([`crate::move_face_net`]).
    Net(NetUnsupported),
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
    /// A curve was refused.
    Curve(CurveError),
    /// A surface query was refused.
    Surface(SurfaceError),
    /// A face's pcurves could not be written.
    Pcurves(PcurveWriteError),
    /// The body has no box.
    NoBox,
    /// A part of the dome failed.
    Dome(DomeDefect),
    /// A tangency proof failed on a valid body.
    Tangency(BodyqError),
    /// An offset of an analytic surface failed in a way its distance cannot cause.
    Offset(OffsetError),
    /// A control-net edit the net refused for its own reason.
    NetEdit(NetEditError),
}

impl LocalError {
    /// The kind: [`ErrorKind::Refused`], [`ErrorKind::Unsupported`], [`ErrorKind::Defect`]
    /// or [`ErrorKind::Cancelled`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Defect(_) => ErrorKind::Defect,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }
}

impl From<LocalRefusal> for LocalError {
    fn from(r: LocalRefusal) -> Self {
        Self::Refused(r)
    }
}

impl From<LocalCause> for LocalError {
    fn from(c: LocalCause) -> Self {
        Self::Unsupported(c)
    }
}

impl From<LocalDefect> for LocalError {
    fn from(d: LocalDefect) -> Self {
        Self::Defect(d)
    }
}

impl From<DomeRefusal> for LocalError {
    fn from(r: DomeRefusal) -> Self {
        Self::Refused(LocalRefusal::Dome(r))
    }
}

impl From<DomeUnsupported> for LocalError {
    fn from(u: DomeUnsupported) -> Self {
        Self::Unsupported(LocalCause::Dome(u))
    }
}

impl From<DomeDefect> for LocalError {
    fn from(d: DomeDefect) -> Self {
        Self::Defect(LocalDefect::Dome(d))
    }
}

impl From<ReplaceRefusal> for LocalError {
    fn from(r: ReplaceRefusal) -> Self {
        Self::Refused(LocalRefusal::Replace(r))
    }
}

impl From<ReplaceUnsupported> for LocalError {
    fn from(u: ReplaceUnsupported) -> Self {
        Self::Unsupported(LocalCause::Replace(u))
    }
}

impl From<DeleteRefusal> for LocalError {
    fn from(r: DeleteRefusal) -> Self {
        Self::Refused(LocalRefusal::Delete(r))
    }
}

impl From<DeleteUnsupported> for LocalError {
    fn from(u: DeleteUnsupported) -> Self {
        Self::Unsupported(LocalCause::Delete(u))
    }
}

impl From<MoveRefusal> for LocalError {
    fn from(r: MoveRefusal) -> Self {
        Self::Refused(LocalRefusal::Move(r))
    }
}

impl From<MoveUnsupported> for LocalError {
    fn from(u: MoveUnsupported) -> Self {
        Self::Unsupported(LocalCause::Move(u))
    }
}

impl From<NetUnsupported> for LocalError {
    fn from(u: NetUnsupported) -> Self {
        Self::Unsupported(LocalCause::Net(u))
    }
}

impl From<ExtendRefusal> for LocalError {
    fn from(r: ExtendRefusal) -> Self {
        Self::Refused(LocalRefusal::Extend(r))
    }
}

impl From<ExtendUnsupported> for LocalError {
    fn from(u: ExtendUnsupported) -> Self {
        Self::Unsupported(LocalCause::Extend(u))
    }
}

impl From<CurveError> for LocalError {
    fn from(e: CurveError) -> Self {
        match e {
            CurveError::Stopped => Self::Stopped,
            e => Self::Defect(LocalDefect::Curve(e)),
        }
    }
}

impl From<SurfaceError> for LocalError {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Stopped => Self::Stopped,
            e => Self::Defect(LocalDefect::Surface(e)),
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
            Self::Refused(LocalRefusal::Dome(r)) => write!(f, "dome refused: {r}"),
            Self::Refused(LocalRefusal::Replace(r)) => write!(f, "replace refused: {r:?}"),
            Self::Refused(LocalRefusal::Delete(r)) => write!(f, "delete refused: {r:?}"),
            Self::Refused(LocalRefusal::Extend(r)) => write!(f, "extend refused: {r:?}"),
            Self::Refused(LocalRefusal::Draft(r)) => write!(f, "draft refused: {r:?}"),
            Self::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend { faces })) => {
                write!(
                    f,
                    "the move would tear faces tangent to the curved faces {faces:?}: remove the \
                     fillets first, or move with reblend"
                )
            }
            Self::Refused(LocalRefusal::Move(r)) => write!(f, "move refused: {r:?}"),
            Self::Refused(LocalRefusal::Net(NetRefusal::Edit(e))) => {
                write!(f, "net edit refused: {e}")
            }
            Self::Unsupported(LocalCause::Dome(DomeUnsupported::Unproven { edge, limit })) => {
                write!(
                    f,
                    "the outline's star shape was not decided on edge {edge} within {limit} subdivisions"
                )
            }
            Self::Unsupported(LocalCause::Dome(u)) => write!(f, "dome not supported: {u:?}"),
            Self::Unsupported(LocalCause::Replace(u)) => {
                write!(f, "replace not supported: {u:?}")
            }
            Self::Unsupported(LocalCause::Move(u)) => write!(f, "move not supported: {u:?}"),
            Self::Unsupported(LocalCause::Net(u)) => write!(f, "net edit not supported: {u}"),
            Self::Unsupported(LocalCause::Draft(u)) => write!(f, "draft not supported: {u:?}"),
            Self::Unsupported(LocalCause::Delete(u)) => write!(f, "delete not supported: {u:?}"),
            Self::Unsupported(LocalCause::Extend(u)) => write!(f, "extend not supported: {u:?}"),
            Self::Defect(d) => write!(f, "defect: {d:?}"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl core::error::Error for LocalError {}
