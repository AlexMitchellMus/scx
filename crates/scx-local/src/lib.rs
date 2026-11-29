// Written for solidcorex. Apache-2.0.
//! solidcorex layer 9: local operations on bodies (research 78, tasks LO1-LO11): move,
//! replace and delete faces with the gap healed, fillet identification and removal, untrim,
//! extend, dome and the face draft.
//!
//! Empty until LO2: the crate exists so that its place in `layers.txt` (after `scx-repair`) is
//! fixed before work starts (task LY3).

pub mod dome;

pub use dome::{DomeDefect, DomeError, DomeRefusal, DomeShape, DomeUnsupported, Domed, Profile, dome};
