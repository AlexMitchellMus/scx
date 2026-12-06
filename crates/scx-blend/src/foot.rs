// Written for solidcorex. Apache-2.0.
//! A foot read by inversion, its refusals typed (row `PF1555`): the pin's drops answer
//! `None` only where the drop was unsuccessful and pass every other error up (`?`, e.g.
//! `strip_below_resolution`, `trim_at_creases.rs`). scx's inversions find the global foot or
//! fail, so a failure is not "no foot": only [`SurfaceError::Undecided`] (a box nothing
//! proved, which the caller reads as unclean) and [`SurfaceError::NotReached`] are taken as
//! none; the budget and `stop` are themselves, and the rest is [`Unread`], a typed refusal
//! (or defect, as its cause says) of the caller's step.

use core::fmt;

use scx_curve::CurveError;
use scx_num::budget::Exhausted;
use scx_num::error::ErrorKind;
use scx_surface::SurfaceError;

/// Why an inversion gave no foot, other than the budget or `stop`: its cause.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Unread {
    /// A surface's inversion.
    Surface(SurfaceError),
    /// A curve's inversion.
    Curve(CurveError),
}

impl Unread {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Surface(e) => e.kind(),
            Self::Curve(e) => e.kind(),
        }
    }
}

impl fmt::Display for Unread {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Surface(e) => write!(f, "a foot on a surface was not read: {e}"),
            Self::Curve(e) => write!(f, "a foot on a curve was not read: {e}"),
        }
    }
}

/// An inversion that gave no foot and is not taken as none.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Footless {
    /// The budget ran out.
    Exhausted(Exhausted),
    /// `stop` was set.
    Stopped,
    /// Anything else (module docs).
    Unread(Unread),
}

/// The foot of a surface's inversion: `None` for an undecided or unreached one (module docs).
pub(crate) fn on_surface<T>(r: Result<T, SurfaceError>) -> Result<Option<T>, Footless> {
    match r {
        Ok(v) => Ok(Some(v)),
        Err(SurfaceError::Undecided { .. } | SurfaceError::NotReached { .. }) => Ok(None),
        Err(SurfaceError::Exhausted(x)) => Err(Footless::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(Footless::Stopped),
        Err(e) => Err(Footless::Unread(Unread::Surface(e))),
    }
}

/// The foot of a curve's inversion: a curve's inversion has no undecided answer, so only the
/// budget and `stop` are not [`Unread`].
pub(crate) fn on_curve<T>(r: Result<T, CurveError>) -> Result<T, Footless> {
    match r {
        Ok(v) => Ok(v),
        Err(CurveError::Exhausted(x)) => Err(Footless::Exhausted(x)),
        Err(CurveError::Stopped) => Err(Footless::Stopped),
        Err(e) => Err(Footless::Unread(Unread::Curve(e))),
    }
}

impl From<Footless> for crate::InsertError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::PlanError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::TraceError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::GeomError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::CornerError {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(u) => Self::Foot(u),
        }
    }
}

impl From<Footless> for crate::runout::Missed {
    fn from(e: Footless) -> Self {
        match e {
            Footless::Exhausted(x) => Self::Exhausted(x),
            Footless::Stopped => Self::Stopped,
            Footless::Unread(_) => Self::Unread,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::InsertError;
    use scx_curve::Unsupported;

    /// An undecided foot is none; a spent budget and a stop are themselves; any other
    /// failure is a typed refusal or defect of the step, never "no foot" (row `PF1555`).
    #[test]
    fn only_an_undecided_foot_is_none() {
        let exhausted = Exhausted { limit: 7 };
        let undecided = on_surface::<()>(Err(SurfaceError::Undecided { t: 0.5 }));
        assert_eq!(undecided, Ok(None));
        assert_eq!(on_surface(Ok(1)), Ok(Some(1)));
        assert_eq!(
            on_surface::<()>(Err(SurfaceError::Exhausted(exhausted))),
            Err(Footless::Exhausted(exhausted))
        );
        assert_eq!(
            on_surface::<()>(Err(SurfaceError::Stopped)),
            Err(Footless::Stopped)
        );
        let defect = SurfaceError::Defect {
            reason: "a box lost",
        };
        assert_eq!(
            on_surface::<()>(Err(defect)),
            Err(Footless::Unread(Unread::Surface(defect)))
        );
        let refused = CurveError::Unsupported(Unsupported::NurbsInversion);
        assert_eq!(
            on_curve::<()>(Err(refused)),
            Err(Footless::Unread(Unread::Curve(refused)))
        );
        assert_eq!(
            on_curve::<()>(Err(CurveError::Stopped)),
            Err(Footless::Stopped)
        );
        // the blend's refusal keeps the inversion's cause and its kind
        let err = InsertError::from(Footless::Unread(Unread::Curve(refused)));
        assert_eq!(err, InsertError::Foot(Unread::Curve(refused)));
        assert_eq!(err.kind(), refused.kind());
        assert_eq!(err.name(), "blend_foot");
    }
}
