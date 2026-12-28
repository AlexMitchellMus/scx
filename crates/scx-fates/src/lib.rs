// Written for solidcorex. Apache-2.0.
//! What became of each face, edge and vertex across a body's edits (research 86 §2, FA1).
//!
//! An operation returns its [`Changes`](scx_brep::Changes); this crate reads them.
//!
//! - [`Fate`] is what one edit did to one entity it started with: kept, modified, split,
//!   merged into another, or deleted. It is derived from the `Changes` when asked and never
//!   stored beside them.
//! - [`Step`] is one edit: its `Changes`, with each entity's heirs found once.
//! - [`History`] is a chain of steps from a start body. [`History::push`] checks that each
//!   step fits the body before it; [`History::follow`] walks a name forward to the entities
//!   it lives on in; [`History::origins`] walks one back to what it came from;
//!   [`History::shared_split`] asks whether an entity is one piece of a split, as the pin's
//!   `mark_shared_split` marked it, but as a query rather than a stored flag.
//! - [`Roles`] are the part each face of a maker's body plays (a wall of a profile segment, a
//!   side of a loft, a cap), built from plain ids and recorded with the [`Step`] that made them.
//! - [`FateError`] is every refusal, typed: a stale or unknown name, a body past the end, a
//!   walk the wrong way, a step that does not fit, a body that is not the history's head.
//!
//! - A [`History`] is also a record (FA3): [`History::to_bytes`] and [`History::to_text`] write
//!   the start's ids, each step's `Changes` and its `Roles`, under its own magic and
//!   version 1; [`History::from_bytes`] and [`History::from_text`] read one back, checking
//!   every step against the one before ([`LoadError`]). Ids are stored, never positions.
//!
//! The walks read each step in order. [`History::fold`] instead composes steps with
//! [`Changes::then`](scx_brep::Changes::then) into one edit, which answers many queries for
//! one composition. The fold and the step-by-step walk give the same forward
//! results and the same body sources when tracing back, including after a merge followed
//! by a split.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod alive;
mod error;
mod fate;
mod history;
mod record;
mod role;
mod step;

pub use error::{Conflict, FateError};
pub use fate::{Fate, Source};
pub use history::History;
pub use record::LoadError;
pub use role::{End, Part, Role, RoleError, Roles, SegmentFaces};
pub use step::Step;
