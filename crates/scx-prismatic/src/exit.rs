// Written for solidcorex. Apache-2.0.
//! [`Featured`], [`exit`] and [`exit_since`]: the contract run at a feature's exit (R19).

use scx_brep::Brep;
use scx_brep::op::{Cx, Done};
use scx_check::{Contacts, ContractError, Proved, contract, contract_since};

use crate::error::{FeatureError, Stage, StepName};
use crate::params::Feature;

/// What a feature returns: [`scx_check::Featured`], with this crate's [`crate::Cause`] as the
/// default cause.
pub type Featured<C = crate::Cause> = scx_check::Featured<C>;

/// Runs [`scx_check::contract`] on the body `done` holds and returns it as [`Featured`].
/// A feature that makes its body from nothing ends here; one that edits a body ends in
/// [`exit_since`]. Nothing else builds a `Featured`.
///
/// `contacts` says whether an edge of more than two fins may pass, as for `contract`.
/// The feature chooses; there is no default.
///
/// # Errors
///
/// [`FeatureError::Contract`] at `feature`'s [`Stage::Contract`], with the contract's own
/// cause.
pub fn exit<C, E>(
    feature: Feature,
    done: Done<C>,
    cx: &mut Cx<'_>,
    contacts: Contacts,
) -> Result<Featured<C>, FeatureError<E>> {
    finish(feature, done, |body| contract(body, cx, contacts))
}

/// As [`exit`], for a feature that edited `base`: [`scx_check::contract_since`] proves only
/// what the edit touched when `base` was proved under the same `contacts` (research 74
/// CF7), and is the whole contract otherwise.
///
/// # Errors
///
/// As [`exit`].
pub fn exit_since<C, E>(
    feature: Feature,
    base: &Brep,
    done: Done<C>,
    cx: &mut Cx<'_>,
    contacts: Contacts,
) -> Result<Featured<C>, FeatureError<E>> {
    finish(feature, done, |body| {
        contract_since(body, base, cx, contacts)
    })
}

fn finish<C, E>(
    feature: Feature,
    done: Done<C>,
    prove: impl FnOnce(&Brep) -> Result<Proved, ContractError>,
) -> Result<Featured<C>, FeatureError<E>> {
    let Done {
        body,
        changes,
        report,
    } = done;
    let proved = prove(&body).map_err(|cause| FeatureError::Contract {
        step: StepName::new(feature, Stage::Contract),
        cause,
    })?;
    Ok(Featured::new(proved, changes, report))
}
