// Written for solidcorex. Apache-2.0.
//! solidcorex layer 9: local operations on bodies (research 78, tasks LO1-LO11): move,
//! replace and delete faces with the gap healed, fillet identification and removal, untrim,
//! extend, dome and the face draft.
//!
//! Built so far:
//!
//! - [`replace_faces`] (LO3): analytic faces put on new analytic surfaces, the body closed
//!   around them with its topology kept.
//!
//! Every operation takes `&Brep`, builds one [`Draft`](scx_brep::Draft) and does not run the
//! result contract (research 78 R11).

mod replace;

pub use replace::{
    ReplaceDefect, ReplaceError, ReplaceRefusal, ReplaceUnsupported, Replaced, replace_faces,
};
