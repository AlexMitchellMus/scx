// Written for solidcorex. Apache-2.0.
//! Features: the common frame of every feature function (research 86 §3, task FE1).
//!
//! A feature composes core operations into a body and computes no geometry itself (R18). This
//! crate holds what every feature shares, and the features: [`to_next`] (FE2) cuts walls or an
//! extension where they first meet other bodies.
//!
//! - [`Featured`] is what a feature returns: the body as [`scx_check::Proved`], what changed,
//!   and the report. A feature builds one only through [`exit`], which runs
//!   [`scx_check::contract`] on the body (R19), so a `Featured` is always a proved body.
//! - [`FeatureError`] is the failure as data: which [`StepName`] failed and a typed cause.
//!   A feature's own cause enum (implementing [`Caused`]) is the `C` of `FeatureError<C>`;
//!   a feature with no enum of its own uses [`Cause`], an error kind and a stable name.
//! - [`Params`] is a feature's parameters as a canonical record (R24). [`Canonical::of`]
//!   writes them through `scx-record`'s binary encoding behind a header and the feature's
//!   tag, so equal parameters give equal bytes and a caller's memo can key on them. The
//!   bytes keep every bit, so `0.0` and `-0.0` are two keys (a missed reuse, never a wrong
//!   one). The memo is the caller's value: a feature holds no state.
//!
//! A feature is a pure function of its inputs: bodies by `&Brep`, [`Params`] and the
//! [`Cx`](scx_brep::op::Cx), whose document and settings belong to the key. Nothing here
//! reads the clock, a random source or a global.

mod error;
mod exit;
mod params;
mod side;
mod to_next;

pub use error::{Cause, Caused, FeatureError, Stage, StepName};
pub use exit::{Featured, exit};
pub use params::{Canonical, Feature, MAGIC, ParamError, Params};
pub use side::{DEPTH, Side, TOUCH, Work, side};
pub use to_next::{Reach, Start, ToNext, ToNextCause, to_next};
