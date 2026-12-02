// Written for solidcorex. Apache-2.0.
//! The pin's error as the solver and integrator difftests compare it, pin-free (80 QK12b):
//! the few shapes of the pin's `SolidError` that `solvers` and `odes` inject or map onto,
//! with the class, operation, typed reason, status and text the pin's error of the same
//! shape has. The two fingerprints the difftests read are here too: [`fp_ode`] (`odes::Fp`,
//! the integrator's) and [`Bits`] (the facade's form for the pin's errors, the solvers').
//!
//! Nothing here reads the pin but [`PinError::to_pin`] (the recorder's build: the pin's
//! side injects the pin's own error of the same shape). The recorded answers hold the pin's
//! own fingerprints, so a word here that drifted from the pin's fails there.

use crate::harness::{Bits, Out};

/// The pin's `ErrorKind`, for the shapes here.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErrorKind {
    InvalidInput,
    Unported,
    Cancelled,
    OutOfFuel,
    PreparationRequired,
    FaceTrimsUnavailable,
    Failed,
    StageFailed,
}

/// The pin's `MassFailure`, for the integrator's two.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MassFailure {
    Integrand,
    StepControl,
}

/// The pin's `BSplineFailure`, for its one failed-routine wrapper.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BSplineFailure {
    RoutineFailed,
}

/// The pin's `NurbsFailure`, for its one failed-routine wrapper.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NurbsFailure {
    BSpline(BSplineFailure),
}

/// The pin's `GeomFailure`, for the solvers' failures.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GeomFailure {
    BrentDidNotConverge {
        iterations: u64,
        at: f64,
        bracket: [f64; 2],
    },
    CallFailed {
        class: ErrorKind,
    },
    NoNodeToSubdivide {
        trees: usize,
    },
    ZeroDifferenceStep {
        parameter: usize,
        at: f64,
    },
}

/// The pin's `Reason`, for the failures above.
#[derive(Debug, Clone, PartialEq)]
pub enum Reason {
    Nurbs(NurbsFailure),
    Mass(MassFailure),
    Geom(GeomFailure),
    /// A layer-0 failure, as the pin's `GeomFailure` of the same name and fields: its
    /// `Debug` and its text (the facade's `num_as_pin`).
    Num {
        debug: String,
        text: String,
    },
}

impl From<MassFailure> for Reason {
    fn from(m: MassFailure) -> Self {
        Self::Mass(m)
    }
}

impl From<NurbsFailure> for Reason {
    fn from(n: NurbsFailure) -> Self {
        Self::Nurbs(n)
    }
}

impl From<GeomFailure> for Reason {
    fn from(g: GeomFailure) -> Self {
        Self::Geom(g)
    }
}

impl Reason {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Geom(GeomFailure::BrentDidNotConverge { .. }) => ErrorKind::StageFailed,
            Self::Geom(GeomFailure::CallFailed { class }) => *class,
            _ => ErrorKind::Failed,
        }
    }
}

impl core::fmt::Display for Reason {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Mass(MassFailure::Integrand) => {
                f.write_str("the integrand is not a finite number")
            }
            Self::Mass(MassFailure::StepControl) => {
                f.write_str("the integrator's step control cannot meet the accuracy")
            }
            Self::Nurbs(NurbsFailure::BSpline(BSplineFailure::RoutineFailed)) => {
                f.write_str("a NURBS routine it calls failed")
            }
            Self::Geom(GeomFailure::BrentDidNotConverge {
                iterations,
                at,
                bracket,
            }) => write!(
                f,
                "stage_failed: the Brent solve did not converge after {iterations} iterations (at {at}, bracket [{}, {}])",
                bracket[0], bracket[1]
            ),
            Self::Geom(GeomFailure::CallFailed { .. }) => f.write_str("a routine it calls failed"),
            Self::Geom(GeomFailure::NoNodeToSubdivide { trees }) => write!(
                f,
                "none of the branch's {trees} trees has a node left to subdivide"
            ),
            Self::Geom(GeomFailure::ZeroDifferenceStep { parameter, at }) => write!(
                f,
                "the difference step of parameter {parameter} at {at} is zero"
            ),
            Self::Num { text, .. } => f.write_str(text),
        }
    }
}

/// The pin's `Failure`, for the shapes above (every one at status `SM_ERR`).
#[derive(Debug, Clone, PartialEq)]
pub struct Failure {
    pub operation: &'static str,
    pub reason: Reason,
    pub cause: Option<PinError>,
}

impl Failure {
    pub fn new(operation: &'static str, reason: impl Into<Reason>) -> Self {
        Self {
            operation,
            reason: reason.into(),
            cause: None,
        }
    }

    #[must_use]
    pub fn caused_by(mut self, cause: PinError) -> Self {
        self.cause = Some(cause);
        self
    }

    pub fn into_error(self) -> PinError {
        PinError::Failed(Box::new(self))
    }
}

/// The pin's upstream `SM_ERR`.
pub const SM_ERR: i32 = 1001;

/// The pin's `SolidError`, for the shapes the solver and integrator difftests make.
#[derive(Clone, PartialEq)]
pub enum PinError {
    InvalidInput {
        operation: &'static str,
        reason: &'static str,
    },
    Unported {
        upstream: &'static str,
        unit: &'static str,
    },
    Cancelled {
        operation: &'static str,
    },
    OutOfFuel {
        operation: &'static str,
        spent: u64,
        limit: u64,
    },
    PreparationRequired {
        operation: &'static str,
    },
    /// On the face of this index.
    FaceTrimsUnavailable {
        operation: &'static str,
        face: u32,
    },
    /// At no entity.
    Upstream {
        operation: &'static str,
        code: i32,
    },
    Failed(Box<Failure>),
}

/// A result with a [`PinError`].
pub type Result<T> = core::result::Result<T, PinError>;

impl PinError {
    pub const fn invalid_input(operation: &'static str, reason: &'static str) -> Self {
        Self::InvalidInput { operation, reason }
    }

    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::InvalidInput { .. } => ErrorKind::InvalidInput,
            Self::Unported { .. } => ErrorKind::Unported,
            Self::Cancelled { .. } => ErrorKind::Cancelled,
            Self::OutOfFuel { .. } => ErrorKind::OutOfFuel,
            Self::PreparationRequired { .. } => ErrorKind::PreparationRequired,
            Self::FaceTrimsUnavailable { .. } => ErrorKind::FaceTrimsUnavailable,
            Self::Upstream { .. } => ErrorKind::Failed,
            Self::Failed(f) => f.reason.kind(),
        }
    }

    pub fn operation(&self) -> &'static str {
        match self {
            Self::InvalidInput { operation, .. }
            | Self::Cancelled { operation }
            | Self::OutOfFuel { operation, .. }
            | Self::PreparationRequired { operation }
            | Self::FaceTrimsUnavailable { operation, .. }
            | Self::Upstream { operation, .. } => operation,
            Self::Unported { upstream, .. } => upstream,
            Self::Failed(f) => f.operation,
        }
    }

    pub const fn sm_status(&self) -> Option<i32> {
        match self {
            Self::Upstream { code, .. } => Some(*code),
            Self::Failed(_) => Some(SM_ERR),
            _ => None,
        }
    }

    pub fn cause(&self) -> Option<&Self> {
        match self {
            Self::Failed(f) => f.cause.as_ref(),
            _ => None,
        }
    }

    /// No shape here is a blend certificate's spent budget.
    pub const fn is_not_certified(&self) -> bool {
        false
    }

    pub const fn is_unported_or_cancelled(&self) -> bool {
        matches!(
            self,
            Self::Unported { .. }
                | Self::Cancelled { .. }
                | Self::OutOfFuel { .. }
                | Self::FaceTrimsUnavailable { .. }
        )
    }

    pub fn mass_failure(&self) -> Option<&MassFailure> {
        match self {
            Self::Failed(f) => match f.reason {
                Reason::Mass(ref m) => Some(m),
                _ => None,
            },
            _ => None,
        }
    }

    /// One frame of the text: its own words without its cause's, and an invalid input
    /// without its reason (the facade's `pin_frame`).
    pub fn frame(&self) -> String {
        match self {
            Self::InvalidInput { operation, .. } => format!("{operation}: invalid input"),
            Self::Failed(f) => format!("{}: {}", f.operation, f.reason),
            e => e.to_string(),
        }
    }

    /// The text frame by frame (the facade's `pin_text`).
    pub fn text(&self) -> String {
        let mut text = self.frame();
        let mut at = self;
        while let Some(c) = at.cause() {
            text.push_str(": ");
            text.push_str(&c.frame());
            at = c;
        }
        text
    }
}

impl core::fmt::Display for PinError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::InvalidInput { operation, reason } => {
                write!(f, "{operation}: invalid input: {reason}")
            }
            Self::Unported { upstream, unit } => {
                write!(
                    f,
                    "unported: upstream `{upstream}` (unit {unit}) is not ported yet"
                )
            }
            Self::Cancelled { operation } => write!(f, "operation cancelled in {operation}"),
            Self::OutOfFuel {
                operation,
                spent,
                limit,
            } => write!(
                f,
                "{operation}: out of fuel: spent {spent} of {limit} work units"
            ),
            Self::PreparationRequired { operation } => {
                write!(f, "{operation}: geometry preparation required")
            }
            Self::FaceTrimsUnavailable { operation, face } => write!(
                f,
                "{operation}: the trims of face {face} cannot be implanted while it is edited"
            ),
            Self::Upstream { operation, code } => write!(f, "{operation}: upstream status {code}"),
            Self::Failed(x) => {
                write!(f, "{}: {}", x.operation, x.reason)?;
                if let Some(c) = &x.cause {
                    write!(f, "; caused by {c}")?;
                }
                Ok(())
            }
        }
    }
}

/// The pin's `Debug` of the error, for the shapes the fingerprints read it of (a failure's
/// is never read: the pin's holds where it was built).
impl core::fmt::Debug for PinError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::InvalidInput { operation, reason } => write!(
                f,
                "InvalidInput {{ operation: {operation:?}, reason: {reason:?} }}"
            ),
            Self::Unported { upstream, unit } => {
                write!(f, "Unported {{ upstream: {upstream:?}, unit: {unit:?} }}")
            }
            Self::Cancelled { operation } => write!(f, "Cancelled {{ operation: {operation:?} }}"),
            Self::OutOfFuel {
                operation,
                spent,
                limit,
            } => write!(
                f,
                "OutOfFuel {{ operation: {operation:?}, spent: {spent}, limit: {limit} }}"
            ),
            Self::PreparationRequired { operation } => {
                write!(f, "PreparationRequired {{ operation: {operation:?} }}")
            }
            Self::FaceTrimsUnavailable { operation, face } => write!(
                f,
                "FaceTrimsUnavailable {{ operation: {operation:?}, entity: Face(FaceId({face})) }}"
            ),
            Self::Upstream { operation, code } => write!(
                f,
                "Upstream {{ operation: {operation:?}, code: {code}, entity: None }}"
            ),
            Self::Failed(x) => write!(f, "Failed({x:?})"),
        }
    }
}

/// The integrator difftests' fingerprint (`odes::Fp`): class, operation, typed reason (an
/// error without one: its `Debug`), text, upstream status and, recursively, cause.
pub fn fp_ode(e: &PinError, o: &mut Out) {
    o.tag(&format!("{:?}", e.kind()));
    o.tag(e.operation());
    match e {
        PinError::Failed(f) => o.tag(&format!("{:?}", f.reason)),
        e => o.tag(&format!("{e:?}")),
    }
    o.tag(&e.to_string());
    o.tag(&format!("{:?}", e.sm_status()));
    if let Some(c) = e.cause() {
        o.tag("caused by");
        fp_ode(c, o);
    }
}

/// The facade's fingerprint of the pin's errors (the solvers'): class; an invalid input
/// by its class alone; else operation, typed geometric failure, frame and cause.
impl Bits for PinError {
    fn bits(&self, o: &mut Out) {
        o.tag(&format!("{:?}", self.kind()));
        if let Self::InvalidInput { .. } = self {
            o.tag("InvalidInput");
            return;
        }
        o.tag(self.operation());
        match self {
            Self::Failed(f) => match &f.reason {
                Reason::Geom(GeomFailure::CallFailed { class }) => {
                    o.tag("CallFailed");
                    o.tag(&format!("{class:?}"));
                }
                Reason::Geom(g) => o.tag(&format!("other {g:?}")),
                Reason::Num { debug, .. } => o.tag(&format!("other {debug}")),
                // (the pin's `Debug` names where its failure was built: never equal)
                r => o.tag(&format!("no typed failure: {r:?}")),
            },
            e => o.tag(&format!("no typed failure: {e:?}")),
        }
        o.tag(&self.frame());
        if let Some(c) = self.cause() {
            c.bits(o);
        }
    }
}

/// A layer-0 error as the pin reports it (the facade's `num_as_pin`): an invalid input by
/// class, a limit as the pin's invalid input with its reason, a failure as the pin's
/// `GeomFailure` of the same name and fields, a call as `CallFailed` with the cause's class.
pub fn num_pin(e: &scx_num::NumError) -> PinError {
    use scx_num::NumError;
    use scx_num::error::Limit as L;
    match e {
        NumError::InvalidInput { operation, .. } => PinError::InvalidInput {
            operation,
            reason: "a typed layer-0 reason",
        },
        NumError::Exhausted { operation, limit } => {
            let reason = match (limit, *operation) {
                (L::Allocation { .. }, "geom::hash_table::HashTable::init_size") => {
                    "bucket count too large"
                }
                (L::Allocation { .. }, "geom::local_solve1d::IterQueue1d::try_new") => {
                    "queue size too large to allocate"
                }
                (L::Allocation { .. }, _) => "matrix too large to allocate",
                (L::MatrixSize { .. }, _) => "matrix larger than MAX_MATRIX_SIZE",
                (L::DerivativeOrder { .. }, _) => "highest derivative exceeds GW_MAX_DERIV",
                (L::SeriesOrder { .. }, _) => "a series' orders exceed SM_GN_MAXS or SM_GN_MAXE",
                _ => "a layer-0 limit the facade does not map",
            };
            PinError::InvalidInput { operation, reason }
        }
        NumError::Failed { operation, failure } => Failure::new(
            operation,
            Reason::Num {
                debug: format!("{failure:?}"),
                text: failure.to_string(),
            },
        )
        .into_error(),
        NumError::Call { operation, cause } => {
            let cause = num_pin(cause);
            Failure::new(
                operation,
                GeomFailure::CallFailed {
                    class: cause.kind(),
                },
            )
            .caused_by(cause)
            .into_error()
        }
    }
}

#[cfg(scx_pin_recorder)]
impl From<PinError> for solidcore::SolidError {
    fn from(e: PinError) -> Self {
        e.to_pin()
    }
}

/// The pin's own error of the same shape: the pin-side integrand and evaluator errors
/// (the recorder's build only).
#[cfg(scx_pin_recorder)]
impl PinError {
    pub fn to_pin(&self) -> solidcore::SolidError {
        use solidcore::SolidError as S;
        use solidcore::error::Failure as F;
        use solidcore::error::mass::MassFailure as M;
        use solidcore::error::nurbs::{BSplineFailure as B, NurbsFailure as N};
        match self {
            Self::InvalidInput { operation, reason } => S::InvalidInput { operation, reason },
            Self::Unported { upstream, unit } => S::Unported { upstream, unit },
            Self::Cancelled { operation } => S::Cancelled { operation },
            Self::OutOfFuel {
                operation,
                spent,
                limit,
            } => S::OutOfFuel {
                operation,
                spent: *spent,
                limit: *limit,
            },
            Self::PreparationRequired { operation } => S::PreparationRequired { operation },
            Self::FaceTrimsUnavailable { operation, face } => S::FaceTrimsUnavailable {
                operation,
                entity: solidcore::error::EntityRef::Face(solidcore::topology::FaceId::from_index(
                    *face,
                )),
            },
            Self::Upstream { operation, code } => S::Upstream {
                operation,
                code: *code,
                entity: None,
            },
            Self::Failed(f) => {
                let x = match f.reason {
                    Reason::Mass(MassFailure::Integrand) => F::new(f.operation, M::Integrand),
                    Reason::Mass(MassFailure::StepControl) => F::new(f.operation, M::StepControl),
                    Reason::Nurbs(_) => F::new(f.operation, N::BSpline(B::RoutineFailed)),
                    _ => unreachable!("no evaluator fails with a solver's failure"),
                };
                match &f.cause {
                    Some(c) => x.caused_by(c.to_pin()),
                    None => x,
                }
                .into_error()
            }
        }
    }
}
