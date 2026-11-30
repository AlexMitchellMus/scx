// Written for solidcorex. Apache-2.0.
//! Why a member's path was not ordered, or a member not laid out or made: one typed cause.

use core::fmt;

use scx_boolean::BooleanError;

use crate::cope::CopeError;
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
    /// An end's cut plane runs along the member there (its normal leans less than
    /// [`MIN_CROSSING`](crate::MIN_CROSSING) from square to the end's tangent), so it never
    /// crosses the member.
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
    /// An end's plane is more than [`MAX_REACH`](crate::MAX_REACH) from the section it cuts.
    TooFar {
        /// The end.
        end: Which,
    },
    /// The two end planes cross inside the section: nothing of the member is left.
    EndsCross,
    /// The side asked for of the target member faces away from the member butted against it.
    FacesAway {
        /// The target, by place in the call.
        target: usize,
    },
    /// Two targets both move the same end.
    SameEnd {
        /// The first target that moves it.
        first: usize,
        /// The second.
        second: usize,
        /// The end.
        end: Which,
    },
    /// None of the targets meets the member.
    MeetsNone,
    /// A trim of a member whose path is not one straight line (`target` none: the member
    /// being trimmed; otherwise the target by place in the call).
    NotStraight {
        /// The target, or none for the trimmed member.
        target: Option<usize>,
    },
    /// The sweep refused the member or could not make it. Bend clearance is the sweep's
    /// [`Refusal::TightArc`](scx_make::Refusal::TightArc): a section reaching an arc's axis.
    Make(MakeError),
    /// The budget ran out before the sweep was started.
    Exhausted(Exhausted),
    /// The caller stopped the call.
    Stopped(Stopped),
    /// The Boolean that cuts the ends refused or failed.
    Boolean(BooleanError),
    /// An end's cope was refused: the cause names the mate and what failed.
    Cope {
        /// The end.
        end: Which,
        /// Why.
        cause: CopeError,
    },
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
            | Self::MitreFolds { .. }
            | Self::TooFar { .. }
            | Self::EndsCross
            | Self::FacesAway { .. }
            | Self::SameEnd { .. }
            | Self::MeetsNone
            | Self::NotStraight { .. } => ErrorKind::Refused,
            Self::Cope { cause, .. } => match cause {
                CopeError::Exhausted(_) => ErrorKind::Exhausted,
                CopeError::Stopped(_) => ErrorKind::Cancelled,
                _ => ErrorKind::Refused,
            },
            Self::Make(e) => e.kind(),
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped(_) => ErrorKind::Cancelled,
            Self::Boolean(e) => e.kind(),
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
            Self::TooFar { .. } => "too_far",
            Self::EndsCross => "ends_cross",
            Self::FacesAway { .. } => "faces_away",
            Self::SameEnd { .. } => "same_end",
            Self::MeetsNone => "meets_none",
            Self::NotStraight { .. } => "not_straight",
            Self::Make(e) => e.name(),
            Self::Exhausted(_) => "exhausted",
            Self::Stopped(_) => "stopped",
            Self::Boolean(e) => e.name(),
            Self::Cope { cause, .. } => cause.name(),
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
            Self::TooFar { end } => write!(
                f,
                "the {} end's plane is too far from the member's section",
                end.name()
            ),
            Self::EndsCross => write!(f, "the end planes cross inside the section"),
            Self::FacesAway { target } => {
                write!(
                    f,
                    "the side asked of target {target} faces away from the member"
                )
            }
            Self::SameEnd { first, second, end } => write!(
                f,
                "targets {first} and {second} both move the {} end",
                end.name()
            ),
            Self::MeetsNone => write!(f, "no target meets the member"),
            Self::NotStraight { target: None } => {
                write!(f, "the member's path is not one straight line")
            }
            Self::NotStraight { target: Some(t) } => {
                write!(f, "target {t}'s path is not one straight line")
            }
            Self::Make(e) => write!(f, "the sweep: {e}"),
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped(e) => write!(f, "{e}"),
            Self::Boolean(e) => write!(f, "the end cuts: {e}"),
            Self::Cope { end, cause } => write!(f, "the {} cope: {cause}", end.name()),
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

impl From<BooleanError> for FramesError {
    fn from(e: BooleanError) -> Self {
        Self::Boolean(e)
    }
}

impl From<MakeError> for FramesError {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}
