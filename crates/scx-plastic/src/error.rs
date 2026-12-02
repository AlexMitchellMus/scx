// Written for solidcorex. Apache-2.0.
//! [`FeatureError`]: a plastic feature's failure as data, with the step it happened at, and the
//! [`Feature`] it names.

use core::fmt;

use scx_check::ContractError;
use scx_num::error::ErrorKind;

/// A plastic feature, by name: the feature of every step.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Feature {
    /// Emboss, wrapped or radial (`FE5`).
    Emboss,
    /// A band of a rim face raised (`PT27`).
    Lip,
}

impl Feature {
    /// The feature's stable name: lowercase letters, digits and `_`.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Emboss => "emboss",
            Self::Lip => "lip",
        }
    }
}

/// Which part of a feature ran.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Stage {
    /// Reading the parameters, before any body is touched.
    Params,
    /// Building a tool body (an extrude, a revolve, a sweep).
    Make,
    /// Choosing which pieces stay.
    Select,
    /// A Boolean.
    Boolean,
    /// The contract at the feature's exit ([`crate::exit_since`]).
    Contract,
}

impl Stage {
    /// The stage's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Params => "params",
            Self::Make => "make",
            Self::Select => "select",
            Self::Boolean => "boolean",
            Self::Contract => "contract",
        }
    }
}

/// The step of a feature that failed: the feature and its stage.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct StepName {
    /// The feature.
    pub feature: Feature,
    /// The stage it was in.
    pub stage: Stage,
}

impl StepName {
    /// The step `stage` of `feature`.
    #[must_use]
    pub const fn new(feature: Feature, stage: Stage) -> Self {
        Self { feature, stage }
    }
}

impl fmt::Display for StepName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} ({})", self.feature.name(), self.stage.name())
    }
}

/// A cause the caller can classify: what to do next, and a stable name.
pub trait Caused {
    /// What the caller can do about it.
    fn kind(&self) -> ErrorKind;
    /// The cause's stable name.
    fn name(&self) -> &'static str;
}

/// Why a feature gave no body. Every variant names its step. `C` is the feature's own
/// cause for an operation it called.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FeatureError<C> {
    /// An operation the feature called failed at `step`.
    Op {
        /// Where.
        step: StepName,
        /// Why.
        cause: C,
    },
    /// The body the feature built does not keep the contract (R19). `step` is the feature's
    /// [`Stage::Contract`].
    Contract {
        /// Where.
        step: StepName,
        /// Which test it failed, or why it was not decided.
        cause: ContractError,
    },
}

impl<C> FeatureError<C> {
    /// The step that failed.
    #[must_use]
    pub const fn step(&self) -> StepName {
        match self {
            Self::Op { step, .. } | Self::Contract { step, .. } => *step,
        }
    }
}

impl<C: Caused> FeatureError<C> {
    /// What the caller can do about it, read from the cause.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Op { cause, .. } => cause.kind(),
            Self::Contract { cause, .. } => cause.kind(),
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Op { cause, .. } => cause.name(),
            Self::Contract { cause, .. } => cause.name(),
        }
    }
}

impl<C: Caused> fmt::Display for FeatureError<C> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {} ({})", self.step(), self.name(), self.kind())
    }
}

impl<C: Caused + fmt::Debug> std::error::Error for FeatureError<C> {}
