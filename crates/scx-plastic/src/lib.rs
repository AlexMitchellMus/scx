// Written for solidcorex. Apache-2.0.
//! Plastic-part features: emboss and raised lips (research 86 §3, task FE5; research 88 PT27
//! and PT38; research 89).
//!
//! A feature composes core operations into a body and computes no geometry itself (R18):
//! [`emboss`] raises or sinks a profile on a face, flat or wrapped on a cylinder; [`raise_band`]
//! and [`rim_band`] raise a band of a rim face as a lip.
//!
//! - [`Featured`] is what a plastic feature returns: the body as [`scx_check::Proved`], what
//!   changed, and the report. It is built only through [`exit_since`], which runs the
//!   contract on what the edit touched, so a `Featured` is always a proved body.
//! - [`FeatureError`] is the failure as data: which [`StepName`] failed and a typed cause.
//!
//! The crate depends on core crates only, never on another feature crate (research 89).

pub mod emboss;
mod error;
mod exit;
mod lip;

pub use error::{Caused, Feature, FeatureError, Stage, StepName};
pub use exit::{Featured, exit_since};
pub use lip::{Lip, LipCause, Rim, RimBand, raise_band, rim_band};
