// Written for solidcorex. Apache-2.0.
//! The sampled arm of the decision site `BendRolled` (row `PF11513`).

use std::convert::Infallible;

use scx_brep::Brep;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Licence, Unproved};

use super::Found;
use crate::plan::BlendAsk;

/// The bends of the rims, their radii and the circles beside them read at samples of the rims.
#[allow(clippy::unnecessary_wraps)]
pub(super) fn found(
    lic: &Licence<'_>,
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<Found, Exhausted>>, Infallible> {
    Ok(lic.unproved(super::found(body, asks, budget, stop)))
}
