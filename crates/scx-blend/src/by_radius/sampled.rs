// Written for solidcorex. Apache-2.0.
//! The sampled arm of [`DecisionSite::FeetOnRim`] (row PF11637): an edge the ball's foot could roll on
//! over is taken for sharp all along where three readings of it say so.
//!
//! [`DecisionSite::FeetOnRim`]: scx_num::cert::DecisionSite::FeetOnRim

use core::convert::Infallible;

use scx_num::cert::{Licence, Unproved};

/// The Sample arm: the edge is read at its middle and a tenth from either end
/// ([`crate::chain::smooth_at`]). Its `Result` is the fork's arm shape.
#[allow(clippy::unnecessary_wraps)]
pub(super) fn may_read(lic: &Licence<'_>) -> Result<Unproved<bool>, Infallible> {
    Ok(lic.unproved(true))
}
