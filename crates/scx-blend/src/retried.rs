// Written for solidcorex. Apache-2.0.
//! A reading taken through the pin's own swallowed refusal: where the pin reads a refusal
//! on the way as "none" (or "not this case") and carries on, scx does the same as the pin
//! writes it, and says so. A helper with no `cx` hands the proof owed up with its value;
//! the nearest caller that holds `cx` notes it on its operation (`cx.scratch.owe`), which
//! records it on the result when the operation finishes (`scx_brep::op::settle`), so the
//! retry shows in results, count files and the sampled ledger (Brett 12-05, parity debt).

use scx_num::cert::Owed;

/// A value, and the proof owed where a refusal on the way to it was taken as the pin takes
/// it ([`Owed::PinRetry`]); `None` where none was.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Retried<T> {
    /// The value read.
    pub(crate) value: T,
    /// The proof owed for the swallowed refusal, if one was.
    pub(crate) retried: Option<Owed>,
}

impl<T> Retried<T> {
    /// `value`, read with no refusal swallowed.
    pub(crate) const fn clean(value: T) -> Self {
        Self {
            value,
            retried: None,
        }
    }

    /// The value, its proof owed (if any) noted on `cx`'s operation (recorded on the result
    /// when it finishes).
    pub(crate) fn noted(self, cx: &mut scx_brep::op::Cx<'_>) -> T {
        if let Some(owed) = self.retried {
            cx.scratch.owe(owed, None);
        }
        self.value
    }

    /// The value, its proof owed (if any) added to `owed`, where the caller gathers what
    /// its reads owe (the first one stands, as `Option::or`).
    pub(crate) fn owing(self, owed: &mut Option<Owed>) -> T {
        *owed = owed.or(self.retried);
        self.value
    }
}
