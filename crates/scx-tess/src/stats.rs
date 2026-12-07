// Written for solidcorex. Apache-2.0.
//! [`PlanStats`] (scx-tess-model's) and the shaping's note of a limit.

pub use scx_tess_model::stats::*;

/// `why` in `limits` once (the pin's `note`).
pub(crate) fn note(limits: &mut Vec<ShapeLimit>, why: ShapeLimit) {
    if !limits.contains(&why) {
        limits.push(why);
    }
}
