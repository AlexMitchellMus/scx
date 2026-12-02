// Written for solidcorex. Apache-2.0.
//! Why a bead was not made (research 62 §10's kinds).

use core::fmt;

use scx_brep::{EdgeId, FaceId};
use scx_make::MakeError;
use scx_num::budget::Exhausted;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_planar::PlanarError;

/// Why no bead was made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BeadError {
    /// The input is wrong, or the bead it asks for does not fit.
    Refused(BeadRefusal),
    /// The input is valid but this build does not make it.
    Unsupported(BeadUnsupported),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
    /// The constructor's own fault.
    Defect(BeadDefect),
}

/// What is wrong with the input, or why the bead does not fit.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BeadRefusal {
    /// The body is under another resolution than the context's document.
    OtherDocument,
    /// The edge is not in the body.
    NoEdge {
        /// The edge asked.
        edge: EdgeId,
    },
    /// The edge does not bound exactly two distinct faces of a solid, each with material on
    /// one side only.
    NotTwoFaces {
        /// The edge.
        edge: EdgeId,
    },
    /// The face `along` names is not one of the edge's two faces.
    AlongNotOnEdge {
        /// The face named.
        face: FaceId,
    },
    /// The edge is an outside or a tangent edge: a bead fills an inside corner only.
    NotInsideCorner {
        /// The edge.
        edge: EdgeId,
    },
    /// A size is not finite, or an angle is outside the open range the corner allows (the
    /// leg angle `a` needs `0 < a < π - wedge`).
    Size {
        /// The value asked, mm or radians.
        value: f64,
    },
    /// A leg, or the chord between the toes, is not above the resolution: the toe lies on
    /// the edge, or on the other toe, within it.
    BelowResolution {
        /// The length, mm.
        length: Length,
        /// The resolution's zone.
        floor: Length,
    },
    /// A crown's sagitta is not finite and above the resolution: a smaller one is the flat
    /// crown, asked as [`crate::Crown::Flat`].
    Crown {
        /// The sagitta asked.
        sagitta: Length,
    },
    /// The toe on `face` lies past the face's trim: `room` is the leg at which it reaches
    /// the trim, in closed form, the largest that fits.
    LegPastFace {
        /// The face.
        face: FaceId,
        /// The leg asked on it.
        leg: Length,
        /// The leg at which the toe reaches the face's trim.
        room: Length,
    },
    /// The crown's sagitta reaches past a face: `fit` is the largest that does not, the
    /// float below the open bound.
    BeadCutsFace {
        /// The sagitta asked.
        asked: Length,
        /// The largest sagitta below the bound.
        fit: Length,
    },
}

/// What this build does not make.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BeadUnsupported {
    /// The edge is not a line, or one of its faces is not a plane: the bead along a curved
    /// joint waits on a swept section.
    CurvedJoint {
        /// The edge.
        edge: EdgeId,
    },
    /// The legs leave a toe angle at or past a right angle (the section's offsets are not
    /// both positive), kept from the pin's refusal (see the crate docs).
    ObtuseToe {
        /// The toe angles at the first and the second toe, radians.
        toe_angles: [f64; 2],
    },
    /// A trim edge of one of the joint's faces is a curve whose room is not in closed form
    /// here (a parabola, a hyperbola or a NURBS curve).
    TrimKind {
        /// The face.
        face: FaceId,
        /// The trim edge.
        edge: EdgeId,
    },
}

/// The constructor's own fault.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BeadDefect {
    /// The section's region refused the checked corners.
    Section(PlanarError),
    /// The extrusion refused the checked section.
    Build(MakeError),
    /// No frame along the checked edge.
    Frame,
}

/// A joint of a [`crate::beads`] call that has no bead, and why.
#[derive(Debug, Clone, PartialEq)]
pub struct JointFailure {
    /// The joint's edge.
    pub edge: EdgeId,
    /// Why [`crate::bead`] made none.
    pub error: BeadError,
}

impl BeadRefusal {
    /// The largest leg that builds on the face the refusal names ([`Self::LegPastFace`]), or
    /// `None` for another cause or when that room is not above `floor` (the resolution's
    /// zone): no leg builds on a face with no room, and a retry at a leg of 0 or NaN would
    /// be a different refusal.
    #[must_use]
    pub fn largest_leg(&self, floor: Length) -> Option<Length> {
        match *self {
            Self::LegPastFace { room, .. } if room.mm().is_finite() && room.mm() > floor.mm() => {
                Some(room)
            }
            _ => None,
        }
    }

    /// The largest crown sagitta that builds ([`Self::BeadCutsFace`]), or `None` for another
    /// cause or when it is not above `floor`: no crown fits, only the flat one.
    #[must_use]
    pub fn largest_sagitta(&self, floor: Length) -> Option<Length> {
        match *self {
            Self::BeadCutsFace { fit, .. } if fit.mm().is_finite() && fit.mm() > floor.mm() => {
                Some(fit)
            }
            _ => None,
        }
    }
}

impl BeadError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(r) => match r {
                BeadRefusal::OtherDocument => "other_document",
                BeadRefusal::NoEdge { .. } => "no_edge",
                BeadRefusal::NotTwoFaces { .. } => "not_two_faces",
                BeadRefusal::AlongNotOnEdge { .. } => "along_not_on_edge",
                BeadRefusal::NotInsideCorner { .. } => "not_inside_corner",
                BeadRefusal::Size { .. } => "size",
                BeadRefusal::BelowResolution { .. } => "below_resolution",
                BeadRefusal::Crown { .. } => "crown",
                BeadRefusal::LegPastFace { .. } => "leg_past_face",
                BeadRefusal::BeadCutsFace { .. } => "bead_cuts_face",
            },
            Self::Unsupported(u) => match u {
                BeadUnsupported::CurvedJoint { .. } => "curved_joint",
                BeadUnsupported::ObtuseToe { .. } => "obtuse_toe",
                BeadUnsupported::TrimKind { .. } => "trim_kind",
            },
            Self::Exhausted(_) => "exhausted",
            Self::Stopped => "stopped",
            Self::Defect(d) => match d {
                BeadDefect::Section(_) => "section",
                BeadDefect::Build(_) => "build",
                BeadDefect::Frame => "frame",
            },
        }
    }
}

impl fmt::Display for BeadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => match *r {
                BeadRefusal::OtherDocument => {
                    write!(f, "the body is under another resolution than the document")
                }
                BeadRefusal::NoEdge { edge } => write!(f, "{edge:?} is not in the body"),
                BeadRefusal::NotTwoFaces { edge } => {
                    write!(f, "{edge:?} does not bound two faces of a solid")
                }
                BeadRefusal::AlongNotOnEdge { face } => {
                    write!(f, "{face:?} is not one of the joint's two faces")
                }
                BeadRefusal::NotInsideCorner { edge } => write!(
                    f,
                    "{edge:?} is an outside or a tangent edge; a bead fills an inside corner"
                ),
                BeadRefusal::Size { value } => {
                    write!(f, "the size {value} is not finite or out of range")
                }
                BeadRefusal::BelowResolution { length, floor } => write!(
                    f,
                    "the length {} mm is not above the resolution {} mm",
                    length.mm(),
                    floor.mm()
                ),
                BeadRefusal::Crown { sagitta } => write!(
                    f,
                    "the sagitta {} mm is not finite and above the resolution",
                    sagitta.mm()
                ),
                BeadRefusal::LegPastFace { face, leg, room } => write!(
                    f,
                    "the leg {} mm passes the trim of {face:?}; {} mm fits",
                    leg.mm(),
                    room.mm()
                ),
                BeadRefusal::BeadCutsFace { asked, fit } => write!(
                    f,
                    "the sagitta {} mm cuts a face; {} mm fits",
                    asked.mm(),
                    fit.mm()
                ),
            },
            Self::Unsupported(u) => match *u {
                BeadUnsupported::CurvedJoint { edge } => {
                    write!(f, "{edge:?} is not a line between two planes")
                }
                BeadUnsupported::ObtuseToe { toe_angles } => write!(
                    f,
                    "a toe angle ({} or {} rad) is not acute",
                    toe_angles[0], toe_angles[1]
                ),
                BeadUnsupported::TrimKind { face, edge } => {
                    write!(f, "the trim {edge:?} of {face:?} is of a kind not read yet")
                }
            },
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
            Self::Defect(d) => match d {
                BeadDefect::Section(e) => write!(f, "the section: {e}"),
                BeadDefect::Build(e) => write!(f, "the extrusion: {e}"),
                BeadDefect::Frame => write!(f, "no frame along the edge"),
            },
        }
    }
}

impl core::error::Error for BeadError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Exhausted(e) => Some(e),
            Self::Defect(BeadDefect::Section(e)) => Some(e),
            Self::Defect(BeadDefect::Build(e)) => Some(e),
            _ => None,
        }
    }
}

impl From<Exhausted> for BeadError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<scx_num::budget::Stopped> for BeadError {
    fn from(_: scx_num::budget::Stopped) -> Self {
        Self::Stopped
    }
}
