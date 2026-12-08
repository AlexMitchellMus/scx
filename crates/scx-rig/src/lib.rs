// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel calls, mapped to scx.
//!
//! SolidCraft's kernel rig (solidcore's `tests/kernel_cases`, exported from SolidCraft) traces
//! every kernel operation a case makes at the boundary between SolidCraft and the kernel: the
//! op's name (`extrude`, `boolean`, `blend_dropping`, ...), its operand bodies and its
//! parameters as JSON. This crate is the one place that maps that call vocabulary to scx:
//!
//! - [`record::open`]: a traced body record (as scx-import-sc's value tree) opened as an scx
//!   body, with the record's own entity order kept so a traced pick by index can be read;
//! - [`profile`]: a traced profile (lines, arcs, cubic NURBS) placed in a plane as scx
//!   segments;
//! - [`check::verdict`]: a result checked at `Scope::Full` and read as SolidCraft reads it
//!   (what fails, what passes with a warning);
//! - [`ops::run`]: one traced operation run through scx, each op's doc line naming the scx
//!   call it maps to. An op with no scx home lands [`Land::Unsupported`] as
//!   `op <name>`: each is a gap of the swap from solidcore to scx.
//!
//! The rig's replay (`scx-difftest`'s `t_rig`) runs whole cases through it; SolidCraft's swap
//! to scx needs the same mapping.

pub mod blend;
pub mod check;
pub mod json;
pub mod ops;
pub mod pick;
pub mod profile;
pub mod record;
pub mod space;
mod split;

use core::fmt;

use scx_num::error::ErrorKind;

pub use pick::Operand;

/// How a call that did not build landed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Land {
    /// scx refused the call, by its error's stable name.
    Refused(String),
    /// scx names the call unsupported, or the call (op, parameter or profile piece) has no
    /// scx mapping yet: `op <name>` for a whole op.
    Unsupported(String),
    /// scx failed (a defect or a budget), by its error's stable name.
    Failed(String),
    /// The traced call is not well formed: a missing parameter, a pick of no entity.
    Input(String),
}

impl Land {
    /// The category word: `refused`, `unsupported`, `failed` or `input`.
    pub const fn category(&self) -> &'static str {
        match self {
            Self::Refused(_) => "refused",
            Self::Unsupported(_) => "unsupported",
            Self::Failed(_) => "failed",
            Self::Input(_) => "input",
        }
    }

    /// Why, after the category.
    pub fn why(&self) -> &str {
        match self {
            Self::Refused(w) | Self::Unsupported(w) | Self::Failed(w) | Self::Input(w) => w,
        }
    }
}

impl fmt::Display for Land {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {}", self.category(), self.why())
    }
}

/// A missing or malformed parameter `what` of `op`.
pub(crate) fn input(op: &str, what: &str) -> Land {
    Land::Input(format!("{op}: {what}"))
}

/// An scx error landed by its kind and stable name: unsupported, refused, or failed (a defect
/// or a budget).
pub(crate) fn landed(kind: ErrorKind, name: &str) -> Land {
    let w = name.to_owned();
    match kind {
        ErrorKind::Unsupported => Land::Unsupported(w),
        ErrorKind::Refused => Land::Refused(w),
        _ => Land::Failed(w),
    }
}
