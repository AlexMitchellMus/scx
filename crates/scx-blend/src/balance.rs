// Written for solidcorex. Apache-2.0.
//! How the work of an operation run inside a blend (a sweep, a Boolean, a split) stands to the budget its
//! caller charges its own steps to.
//!
//! A sweep notes its work in the scratch ([`scx_brep::op::Scratch::charged`]), a Boolean and a split state
//! theirs in the report, and where they fail note it as in no report. A route that cuts several regions one
//! after another has all of it on one budget ([`Share::One`]): each operation starts on what is left, and
//! what it spent is charged to the budget and noted in the scratch once, finished or not.

use scx_brep::op::Cx;
use scx_num::budget::{Budget, Exhausted};

/// Whether the operations run inside a step share the budget of its caller.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Share {
    /// Each has the context's own budget, and the caller accounts for the steps it charged alone.
    Apart,
    /// All are on the caller's budget.
    One,
}

impl Share {
    /// `f` run by this share of `budget`; `work` is what only its report states.
    ///
    /// # Errors
    ///
    /// A spent budget.
    pub(crate) fn run<T>(
        self,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Cx<'_>) -> T,
        work: impl FnOnce(&T) -> u64,
    ) -> Result<T, Exhausted> {
        match self {
            Self::Apart => Ok(f(cx)),
            Self::One => on_balance(budget, cx, f, work),
        }
    }
}

/// `f` run on what `budget` has left, what it spent charged to it once: what the scratch notes inside, and
/// what only its report, `work`, carries.
///
/// # Errors
///
/// A spent budget.
pub(crate) fn on_balance<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> T,
    work: impl FnOnce(&T) -> u64,
) -> Result<T, Exhausted> {
    let (before, since) = (budget.used(), cx.scratch.unreported());
    let made = cx.metered(budget, f);
    let inside = budget.used().saturating_sub(before);
    let lost = cx.scratch.take_unreported(since);
    let rest = work(&made).saturating_sub(inside).saturating_add(lost);
    cx.scratch.note_charged(rest);
    budget.charge(rest)?;
    Ok(made)
}

/// `f`, a reading that charges its steps to `budget` and notes nothing itself, with what it spent noted in
/// the scratch, finished or not.
pub(crate) fn noted<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> T,
) -> T {
    let before = budget.used();
    let read = f(budget, cx);
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    read
}
