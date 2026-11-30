// Written for solidcorex. Apache-2.0.
//! Why a member's path was not ordered, or a member not laid out or made: one typed cause.

use core::fmt;

use scx_make::{FrameError, MakeError};
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;

/// One end of a member: where its path starts, or where it ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Which {
    /// The path's start.
    Start,
    /// The path's end.
    End,
}

impl Which {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Start => "start",
            Self::End => "end",
        }
    }
}

/// Valid input this build does not make yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unsupported {
    /// An end that is not square: the cut is FR2's (one Boolean for both ends, research 86
    /// §8), so [`member`](crate::member) builds square ends only until then.
    CutEnd {
        /// The end.
        end: Which,
    },
}

/// This crate's own fault: a frame that a valid member always has could not be laid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Defect {
    /// The section's frame at an end.
    Frame {
        /// The end.
        end: Which,
    },
}

/// Why a path was not ordered, or a member not laid out or made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FramesError {
    /// The path's own cause (scx-make's): no pieces or too many, a piece that is not valid, a
    /// gap between pieces, a fold.
    Path(FrameError),
    /// Piece `index` does not leave along the tangent the piece before it arrives with: the
    /// path turns `angle` radians there. A member is bent stock, so its path is a tangent
    /// chain; a corner is a joint between two members, or a bend arc still to draw.
    NotTangent {
        /// The piece after the corner.
        index: usize,
        /// The turn (radians, in `(0, pi)`).
        angle: f64,
    },
    /// The path ends where it starts (within the resolution): stock has two ends.
    Closed,
    /// The section's turn about the path is not finite.
    Turn(f64),
    /// An end's cut plane runs along the member there (its normal is exactly square to the
    /// end's tangent), so it never crosses the member.
    CutAlong {
        /// The end.
        end: Which,
    },
    /// A mitre's mating member runs back along this one at the joint, so the two have no
    /// bisecting plane.
    MitreFolds {
        /// The end.
        end: Which,
    },
    /// The sweep refused the member or could not make it. Bend clearance is the sweep's
    /// [`Refusal::TightArc`](scx_make::Refusal::TightArc): a section reaching an arc's axis.
    Make(MakeError),
    /// The budget ran out before the sweep was started.
    Exhausted(Exhausted),
    /// The caller stopped the call.
    Stopped(Stopped),
    /// Valid input this build does not make yet.
    Unsupported(Unsupported),
    /// The crate's own fault.
    Defect(Defect),
}

impl FramesError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Path(_)
            | Self::NotTangent { .. }
            | Self::Closed
            | Self::Turn(_)
            | Self::CutAlong { .. }
            | Self::MitreFolds { .. } => ErrorKind::Refused,
            Self::Make(e) => e.kind(),
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped(_) => ErrorKind::Cancelled,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Path(e) => e.name(),
            Self::NotTangent { .. } => "not_tangent",
            Self::Closed => "closed",
            Self::Turn(_) => "turn",
            Self::CutAlong { .. } => "cut_along",
            Self::MitreFolds { .. } => "mitre_folds",
            Self::Make(e) => e.name(),
            Self::Exhausted(_) => "exhausted",
            Self::Stopped(_) => "stopped",
            Self::Unsupported(Unsupported::CutEnd { .. }) => "cut_end",
            Self::Defect(Defect::Frame { .. }) => "end_frame",
        }
    }
}

impl fmt::Display for FramesError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Path(e) => write!(f, "the member's path: {e}"),
            Self::NotTangent { index, angle } => write!(
                f,
                "piece {index} turns {angle} rad from the piece before it: a member's path is a tangent chain"
            ),
            Self::Closed => write!(f, "the member's path ends where it starts"),
            Self::Turn(t) => write!(f, "the section's turn {t} is not finite"),
            Self::CutAlong { end } => {
                write!(f, "the {} cut runs along the member", end.name())
            }
            Self::MitreFolds { end } => write!(
                f,
                "the mitre's mating member at the {} runs back along the member",
                end.name()
            ),
            Self::Make(e) => write!(f, "the sweep: {e}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped(e) => write!(f, "{e}"),
            Self::Unsupported(Unsupported::CutEnd { end }) => write!(
                f,
                "the {} end is cut, and cut ends are not made yet",
                end.name()
            ),
            Self::Defect(Defect::Frame { end }) => {
                write!(f, "no section frame at the {} end", end.name())
            }
        }
    }
}

impl core::error::Error for FramesError {}

impl From<FrameError> for FramesError {
    fn from(e: FrameError) -> Self {
        Self::Path(e)
    }
}

impl From<MakeError> for FramesError {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}
