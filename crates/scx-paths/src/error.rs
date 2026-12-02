// Written for solidcorex. Apache-2.0.
//! [`Caused`]: what a path feature's cause tells the caller.

use scx_num::error::ErrorKind;

/// A cause the caller can classify: what to do next, and a stable name.
pub trait Caused {
    /// What the caller can do about it.
    fn kind(&self) -> ErrorKind;
    /// The cause's stable name.
    fn name(&self) -> &'static str;
}
