// Written for solidcorex. Apache-2.0.
//! [`Featured`] and [`exit`]: the contract run at a feature's exit (R19).

use scx_brep::Changes;
use scx_brep::op::{Cx, Done, Report};
use scx_check::{Contacts, Proved, contract};

use crate::error::{FeatureError, Stage, StepName};
use crate::params::Feature;

/// What a feature returns: a proved body, what changed and the report.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Featured<C = crate::Cause> {
    /// The body, proved manifold, closed and outward. The next feature reads
    /// `featured.body.body()`.
    pub body: Proved,
    /// What the feature changed in the body it was given, by entity id (R21).
    pub changes: Changes,
    /// What the feature says besides.
    pub report: Report<C>,
}

/// Runs [`scx_check::contract`] on the body `done` holds and returns it as [`Featured`].
/// Every feature ends here; nothing else builds a `Featured`.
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
    let Done {
        body,
        changes,
        report,
    } = done;
    let proved = contract(&body, cx, contacts).map_err(|cause| FeatureError::Contract {
        step: StepName::new(feature, Stage::Contract),
        cause,
    })?;
    Ok(Featured {
        body: proved,
        changes,
        report,
    })
}
