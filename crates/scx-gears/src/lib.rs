// Written for solidcorex. Apache-2.0.
//! Gear features: toothed bodies and splines made from `scx-teeth` outlines (research 86 §3,
//! tasks `FE4` and `FE6c`; research 89).
//!
//! A feature composes core operations into a body and computes no geometry itself (R18):
//! [`gear`] extrudes a wheel's outline; [`spline_body`] makes a splined shaft or hub from
//! nothing; [`shaft_spline`] cuts a spline into a part's round face in one subtraction.
//! [`pin_record`] reads a spline the pin wrote.
//!
//! - [`Kernel`] is the kernel operations a gear feature uses, and the only way it reaches a
//!   kernel (ruling D49): every feature is generic over it. A feature returns the kernel's
//!   [`Kernel::Featured`], made only by [`Kernel::prove_made`] or [`Kernel::prove_edit`], which
//!   run the contract, so what a feature returns is always a proved body. scx implements the
//!   trait in `scx-gears-scx`.
//! - [`FeatureError`] is the failure as data: which [`StepName`] failed and a typed cause.
//! - [`Params`] is a gear feature's parameters as a canonical record (R24): [`Canonical::of`]
//!   writes them behind this crate's own [`MAGIC`] (`SCXG`) and the [`Feature`] tag.
//!   [`GearParams::build`] regenerates the teeth from the saved rack in a caller-supplied frame.
//!
//! The crate depends on the plain-value crates and its own [`Kernel`] only, never on another
//! feature crate (research 89) nor on a kernel crate's bodies or operations.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod error;
mod exit;
mod gear_record;
mod kernel;
mod params;
mod round_end;
mod shaft_spline;
mod spline_record;
mod toothed;

pub use error::{Caused, FeatureError, Stage, StepName};
pub use gear_record::{GearForm, GearParams};
pub use kernel::{Combine, Kernel, KernelError};
pub use params::{Canonical, Feature, MAGIC, ParamError, Params};
pub use shaft_spline::{
    Fit, Place, Seat, SplineBody, SplineCause, SplineError, Unbuilt, shaft_spline, spline_body,
};
pub use spline_record::{PIN_DEDENDUM, Spline, pin_record};
pub use toothed::{
    Fill, Gear, Measure, Teeth, ToothedBody, ToothedCause, ToothedError, gear, toothed,
};
