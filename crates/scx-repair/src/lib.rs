// Written for solidcorex. Apache-2.0.
//! Certified repair of bodies (research 75, tasks RP1-RP8): [`heal`] with items per defect;
//! later, sewing within a gap, hole patches and analytic rebuild, none needing Booleans.
//!
//! - [`heal`] does each [`Item`] only when every edit it makes is certified within the
//!   accuracies the body records, so the result is valid by construction and no accuracy
//!   grows. RP1 builds the short-edge [`Cluster`]: vertices within coincidence joined by
//!   edges, merged at one point, on lines and planes exactly.
//! - Items are in order and an [`OnItemFailure`] says what a failing one does (01 §5.2).
//! - [`rebuild_analytic`] (RP7) puts each NURBS face a certificate proves a plane, cylinder,
//!   cone, sphere or torus on that surface, its pcurves written again; a refuted or
//!   undecided face is kept and named in [`Rebuild::faces`].
//! - Errors are [`RepairError`] in 01 §5.1's shape; an item's cause is a [`HealCause`] or a
//!   [`RebuildCause`].

mod error;
mod heal;
mod rebuild;

pub use error::{HealCause, RebuildCause, RepairCause, RepairDefect, RepairError};
pub use heal::{Cluster, Item, OnItemFailure, heal, items};
pub use rebuild::{FaceRebuild, Outcome, Rebuild, rebuild_analytic, rebuild_items};
