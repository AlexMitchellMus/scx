// Written for solidcorex. Apache-2.0.
//! [`ViewError`]: why a piece or an outline could not be drawn as points, a spline or profile
//! segments (TE6), and [`SectionRefusal`]: why a section of a tooth space has none. Each names
//! its cause; nothing is a flag or a status number.

use core::fmt;

use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_nurbs::NurbsError;
use scx_nurbs::fit::{Ended, FitError};

use crate::error::{TeethError, TooMany};

/// Why a view could not be made.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum ViewError {
    /// The aim is not a number above zero.
    Aim {
        /// The aim given.
        value: f64,
    },
    /// The aim is at or under the rounding of the evaluation: no chord or span can be proved
    /// within it.
    AimTooFine {
        /// The aim given.
        aim: f64,
        /// The least bound the rounding allows here.
        floor: f64,
    },
    /// A piece is a segment kind with no view (an ellipse arc or a cubic is not a piece an
    /// outline holds; a circle is not part of a loop of teeth).
    NotDrawable,
    /// A point, a bound or a control was not finite.
    NotFinite,
    /// A parameter interval had no floating-point room to be halved.
    NoRoom,
    /// The spline search stopped before every span was within the aim.
    NotWithin {
        /// Why it stopped.
        ended: Ended,
        /// The bound it reached.
        bound: f64,
    },
    /// A span of the fit turns through half a turn or more, or has coincident controls, so it
    /// is not a cubic segment of a profile.
    SpanTurns {
        /// The span's number, from 0.
        span: usize,
    },
    /// The fit refused its input.
    Fit(FitError),
    /// The B-spline layer refused a knot insertion.
    Nurbs(NurbsError),
    /// A tooth's own numbers.
    Teeth(TeethError),
    /// A section has none.
    Section(SectionRefusal),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The whole outline would be longer than one may be, whatever the budget.
    TooMany(TooMany),
    /// The caller stopped it.
    Stopped(Stopped),
}

/// Why a section of a tooth space has none.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SectionRefusal {
    /// The floor has no pieces.
    EmptyFloor,
    /// A corner of the space is not finite.
    NotFinite,
    /// The two corners of the space lie on one ray from the axis: it has no width.
    NoWidth,
    /// The space is as wide as a cutter's section can reach round (170 degrees) or wider: it
    /// ends square ([`space_region`](crate::section::space_region)).
    TooWide,
    /// The circle does not lie outside both corners (or its radius is not finite).
    CircleInside,
}

impl ViewError {
    /// What the caller does next.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(_) | Self::TooMany(_) => ErrorKind::Exhausted,
            Self::Stopped(_) => ErrorKind::Cancelled,
            Self::NoRoom | Self::NotWithin { .. } | Self::AimTooFine { .. } => {
                ErrorKind::Unsupported
            }
            _ => ErrorKind::Refused,
        }
    }
}

impl From<TooMany> for ViewError {
    fn from(e: TooMany) -> Self {
        Self::TooMany(e)
    }
}

impl From<Exhausted> for ViewError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for ViewError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

impl From<SectionRefusal> for ViewError {
    fn from(e: SectionRefusal) -> Self {
        Self::Section(e)
    }
}

impl From<NurbsError> for ViewError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}

impl fmt::Display for SectionRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::EmptyFloor => "the space's floor has no pieces",
            Self::NotFinite => "a corner of the space is not finite",
            Self::NoWidth => "the space's corners lie on one ray from the axis",
            Self::TooWide => "the space is too wide for a cutter's section",
            Self::CircleInside => "the circle does not lie outside the space's corners",
        })
    }
}

impl fmt::Display for ViewError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Aim { value } => write!(f, "the aim {value} is not a number above zero"),
            Self::AimTooFine { aim, floor } => {
                write!(f, "the aim {aim} is under the rounding bound {floor}")
            }
            Self::NotDrawable => f.write_str("this kind of segment has no view here"),
            Self::NotFinite => f.write_str("a point or a bound is not finite"),
            Self::NoRoom => f.write_str("a parameter interval cannot be halved in doubles"),
            Self::NotWithin { ended, bound } => {
                let why = match ended {
                    Ended::Within => "within the aim",
                    Ended::Cap => "at the cap on control points",
                    Ended::Floor => "under the rounding of the source's certificate",
                    Ended::NoRoom => "with no room to halve an interval",
                };
                write!(f, "the fit ended ({why}) at a bound of {bound}")
            }
            Self::SpanTurns { span } => {
                write!(
                    f,
                    "span {span} of the fit is not a cubic segment of a profile"
                )
            }
            Self::Fit(e) => e.fmt(f),
            Self::Nurbs(e) => e.fmt(f),
            Self::Teeth(e) => e.fmt(f),
            Self::Section(e) => e.fmt(f),
            Self::Exhausted(e) => e.fmt(f),
            Self::TooMany(e) => e.fmt(f),
            Self::Stopped(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for ViewError {}
