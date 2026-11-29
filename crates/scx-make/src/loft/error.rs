// Written for solidcorex. Apache-2.0.
//! Why a loft was not made: the causes of [`MakeError::Loft`](crate::MakeError::Loft).

use core::fmt;

use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_nurbs::NurbsError;
use scx_nurbs_surface::NurbsSurfaceError;
use scx_nurbs_surface::fit::SurfaceFitError;
use scx_nurbs_surface::skin::SkinError;
use scx_surface::SurfaceError;

use super::pair::PairError;

/// Which end of a loft.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum End {
    /// The first section's.
    Start,
    /// The last section's.
    End,
}

impl End {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Start => "start",
            Self::End => "end",
        }
    }
}

/// Why the input of a loft is refused: the caller can change it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LoftRefusal {
    /// A loft needs two sections at least.
    TooFewSections {
        /// How many were given.
        count: usize,
    },
    /// A section's segments do not join end to start within the resolution, round to the
    /// first, or a section has none.
    Open {
        /// Which section.
        section: usize,
        /// Which segment does not end where the next starts.
        segment: usize,
    },
    /// A segment of a section has no length: an arc of no turn or no radius, or a circle of
    /// no radius, or a segment of a kind the loft does not take.
    Degenerate {
        /// Which section.
        section: usize,
        /// Which segment.
        segment: usize,
    },
    /// A coordinate of a section is not finite.
    NotFinite {
        /// Which section.
        section: usize,
    },
    /// A square end's weight is not a finite number above 0.
    Weight {
        /// Which end.
        end: End,
        /// The weight given.
        value: f64,
    },
    /// A square end's neighbouring section has its centre within the resolution of the end
    /// section's plane: the end has no side to leave to.
    NoSide {
        /// Which end.
        end: End,
    },
    /// The second section's centre is within the resolution of the first section's plane:
    /// the loft has no direction to run in.
    StepInPlane,
    /// The tolerance of a guided loft is not above the document's resolution.
    Tolerance {
        /// The tolerance given, in mm.
        value: f64,
    },
    /// A guide's node is outside its rail's or the skin's domain.
    Node {
        /// Which rail.
        rail: usize,
        /// Which wire.
        wire: usize,
    },
    /// A guide gave no node, or a station of another form than the sections'.
    Guide {
        /// Which wire.
        wire: usize,
    },
}

/// Something that went wrong inside the loft: our fault, never the input's.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LoftDefect {
    /// A section curve could not be built.
    Nurbs(NurbsError),
    /// The skin could not be cut into walls or have its boundaries read.
    Surface(NurbsSurfaceError),
    /// The skin could not be made.
    Skin(SkinError),
    /// The sections' parameters across the skin could not be found.
    Fit(SurfaceFitError),
    /// The certificate failed for a reason other than the budget or the stop.
    Certificate(SurfaceError),
    /// The matched sections came out with different counts of segments.
    Matching,
}

/// Why no loft was made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LoftError {
    /// The input is wrong.
    Refused(LoftRefusal),
    /// The pairing of section `section` with the one before it failed.
    Pair {
        /// The later section of the pair.
        section: usize,
        /// Why.
        cause: PairError,
    },
    /// A span of a guided loft has no bound at all at the wire cap: a weight of the skin not
    /// proved positive, or a degree past what the certificate reads.
    Unbounded {
        /// Which rail.
        rail: usize,
        /// Which span, between wires `span` and `span + 1`.
        span: usize,
    },
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the loft.
    Stopped(Stopped),
    /// Our fault.
    Defect(LoftDefect),
}

impl LoftError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Pair { cause, .. } => cause.kind(),
            Self::Unbounded { .. } => ErrorKind::Unsupported,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped(_) => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(LoftRefusal::TooFewSections { .. }) => "loft_too_few_sections",
            Self::Refused(LoftRefusal::Open { .. }) => "loft_section_open",
            Self::Refused(LoftRefusal::Degenerate { .. }) => "loft_segment_degenerate",
            Self::Refused(LoftRefusal::NotFinite { .. }) => "loft_not_finite",
            Self::Refused(LoftRefusal::Weight { .. }) => "loft_end_weight",
            Self::Refused(LoftRefusal::NoSide { .. }) => "loft_end_no_side",
            Self::Refused(LoftRefusal::StepInPlane) => "loft_step_in_plane",
            Self::Refused(LoftRefusal::Tolerance { .. }) => "loft_tolerance",
            Self::Refused(LoftRefusal::Node { .. }) => "loft_guide_node",
            Self::Refused(LoftRefusal::Guide { .. }) => "loft_guide",
            Self::Pair { cause, .. } => cause.name(),
            Self::Unbounded { .. } => "loft_unbounded",
            Self::Exhausted(_) => "exhausted",
            Self::Stopped(_) => "stopped",
            Self::Defect(LoftDefect::Nurbs(_)) => "loft_curve",
            Self::Defect(LoftDefect::Surface(_)) => "loft_surface",
            Self::Defect(LoftDefect::Skin(_)) => "loft_skin",
            Self::Defect(LoftDefect::Fit(_)) => "loft_parameters",
            Self::Defect(LoftDefect::Certificate(_)) => "loft_certificate",
            Self::Defect(LoftDefect::Matching) => "loft_matching",
        }
    }
}

impl fmt::Display for LoftError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(LoftRefusal::TooFewSections { count }) => {
                write!(f, "a loft needs two sections at least, not {count}")
            }
            Self::Refused(LoftRefusal::Open { section, segment }) => write!(
                f,
                "section {section} is not closed: segment {segment} does not end where the next starts"
            ),
            Self::Refused(LoftRefusal::Degenerate { section, segment }) => write!(
                f,
                "segment {segment} of section {section} is degenerate or of a kind the loft does not take"
            ),
            Self::Refused(LoftRefusal::NotFinite { section }) => {
                write!(f, "section {section} has a coordinate that is not finite")
            }
            Self::Refused(LoftRefusal::Weight { end, value }) => write!(
                f,
                "the {} end's weight {value} is not a finite number above 0",
                end.name()
            ),
            Self::Refused(LoftRefusal::NoSide { end }) => write!(
                f,
                "the {} end is square to its plane but the next section's centre lies in it",
                end.name()
            ),
            Self::Refused(LoftRefusal::StepInPlane) => {
                write!(f, "the second section's centre lies in the first's plane")
            }
            Self::Refused(LoftRefusal::Tolerance { value }) => write!(
                f,
                "the loft's tolerance {value} mm is not above the resolution"
            ),
            Self::Refused(LoftRefusal::Node { rail, wire }) => write!(
                f,
                "rail {rail}'s node on wire {wire} is outside the rail's or the skin's domain"
            ),
            Self::Refused(LoftRefusal::Guide { wire }) => write!(
                f,
                "the guide gave no node for wire {wire}, or a station unlike the sections"
            ),
            Self::Pair { section, cause } => {
                write!(f, "pairing section {section} with the one before: {cause}")
            }
            Self::Unbounded { rail, span } => {
                write!(f, "rail {rail} has no bound on span {span} at the wire cap")
            }
            Self::Exhausted(e) => e.fmt(f),
            Self::Stopped(e) => e.fmt(f),
            Self::Defect(LoftDefect::Nurbs(e)) => write!(f, "a loft section curve: {e}"),
            Self::Defect(LoftDefect::Surface(e)) => write!(f, "the loft's skin: {e}"),
            Self::Defect(LoftDefect::Skin(e)) => write!(f, "skinning the loft: {e}"),
            Self::Defect(LoftDefect::Fit(e)) => write!(f, "the loft's parameters: {e}"),
            Self::Defect(LoftDefect::Certificate(e)) => write!(f, "the loft's certificate: {e}"),
            Self::Defect(LoftDefect::Matching) => {
                write!(f, "the matched sections have different segment counts")
            }
        }
    }
}

impl core::error::Error for LoftError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Pair { cause, .. } => Some(cause),
            Self::Exhausted(e) => Some(e),
            Self::Stopped(e) => Some(e),
            Self::Defect(LoftDefect::Nurbs(e)) => Some(e),
            Self::Defect(LoftDefect::Surface(e)) => Some(e),
            Self::Defect(LoftDefect::Skin(e)) => Some(e),
            Self::Defect(LoftDefect::Fit(e)) => Some(e),
            Self::Defect(LoftDefect::Certificate(e)) => Some(e),
            Self::Refused(_) | Self::Unbounded { .. } | Self::Defect(LoftDefect::Matching) => None,
        }
    }
}

impl From<LoftDefect> for LoftError {
    fn from(d: LoftDefect) -> Self {
        Self::Defect(d)
    }
}

impl From<LoftRefusal> for LoftError {
    fn from(r: LoftRefusal) -> Self {
        Self::Refused(r)
    }
}

impl From<NurbsError> for LoftError {
    fn from(e: NurbsError) -> Self {
        Self::Defect(LoftDefect::Nurbs(e))
    }
}

impl From<NurbsSurfaceError> for LoftError {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Defect(LoftDefect::Surface(e))
    }
}

impl From<SkinError> for LoftError {
    fn from(e: SkinError) -> Self {
        Self::Defect(LoftDefect::Skin(e))
    }
}

impl From<SurfaceError> for LoftError {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Exhausted(x) => Self::Exhausted(x),
            SurfaceError::Stopped => Self::Stopped(Stopped),
            other => Self::Defect(LoftDefect::Certificate(other)),
        }
    }
}
