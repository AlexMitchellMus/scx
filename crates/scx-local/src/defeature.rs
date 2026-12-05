// Written for solidcorex. Apache-2.0.
//! Features taken off a body in turn, each by [`delete_faces`](crate::delete_faces)' closure,
//! and those that do not come off kept: the pin's feature executive
//! (`blend/feature_executive.rs`, `FeatureExecutive::do_defeature`, `take_off`).
//!
//! Each [`Feature`] is a set of faces and how its gap closes ([`Rebuild`]). The features come
//! off in the order given, each from the body the ones before it left, and the changes compose
//! ([`Changes::then`](scx_brep::Changes::then)). A feature whose deletion is refused stays in
//! the body and is reported as a [`Skipped`] item, its refusal the cause: the pin's kept
//! feature and its limit. A feature named by a face an earlier feature's heal took away is
//! refused as [`LocalRefusal::NoFace`]. When none comes off, the call is refused with the
//! first kept feature's refusal, as the pin refuses with its limit. An unsupported closure, a
//! defect and the stop flag end the call: the input is read only, so the base is as it was
//! (the pin puts its snapshot back).
//!
//! Not ported: the feature found from a seed face and loop edges
//! (`add_feature_with_edges`, `collect_faces`); the separated feature body and its own
//! rebuild (`feature_rb_type`, `fbrep`); the base extension distance (`base_ext_dist`; a
//! reach is [`crate::delete_faces_within`]'s, for rings); crossing patches joined
//! (`trimmed_crossing_base_patches`, `join_patches`).

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report, Skipped};
use scx_brep::{Brep, FaceId};

use crate::delete::{Rebuild, delete_by};
use crate::error::{LocalError, LocalRefusal};

/// A feature to take off: its faces and how the gap they leave closes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Feature {
    /// The faces, each once.
    pub faces: Vec<FaceId>,
    /// How the gap closes.
    pub rebuild: Rebuild,
}

impl Feature {
    /// `faces`, the gap closed by the neighbours running on ([`Rebuild::Extend`]).
    #[must_use]
    pub const fn extended(faces: Vec<FaceId>) -> Self {
        Self {
            faces,
            rebuild: Rebuild::Extend,
        }
    }

    /// `faces`, each gap cycle capped by its plane ([`Rebuild::PlanarCap`]).
    #[must_use]
    pub const fn capped(faces: Vec<FaceId>) -> Self {
        Self {
            faces,
            rebuild: Rebuild::PlanarCap,
        }
    }
}

/// `body` with `features` taken off in turn (module docs). The report's skipped items are the
/// kept features, by index into `features`, each with its refusal (round 0); its work is the
/// deletions'.
///
/// # Errors
///
/// - [`LocalRefusal::NoFaces`] for no features; when no feature comes off, the first kept
///   feature's refusal.
/// - A deletion's [`LocalError::Unsupported`], [`LocalError::Defect`] and
///   [`LocalError::Stopped`], as [`crate::delete_faces`].
pub fn defeature(
    body: &Brep,
    features: &[Feature],
    cx: &mut Cx<'_>,
) -> Result<Done<LocalRefusal>, LocalError> {
    if features.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    let mut made: Option<Done<LocalRefusal>> = None;
    let mut kept: Vec<Skipped<LocalRefusal>> = Vec::new();
    let mut work = 0_u64;
    for (item, feature) in features.iter().enumerate() {
        let now = made.as_ref().map_or(body, |d| &d.body);
        match delete_by(now, &feature.faces, &BTreeMap::new(), feature.rebuild, cx) {
            Ok(next) => {
                work = work.saturating_add(next.report.work);
                let mut raised = next.report.raised;
                let changes = match made {
                    None => next.changes,
                    Some(was) => {
                        raised.extend(was.report.raised);
                        was.changes.then(next.changes, &next.body, |o| o)
                    }
                };
                made = Some(Done::new(
                    next.body,
                    changes,
                    Report::new(Vec::new(), Vec::new(), raised, work),
                ));
            }
            Err(LocalError::Refused(cause)) => kept.push(Skipped {
                item,
                round: 0,
                cause,
            }),
            Err(e) => return Err(e),
        }
    }
    let Some(done) = made else {
        let first = kept.into_iter().next().map(|k| k.cause);
        return Err(first.unwrap_or(LocalRefusal::NoFaces).into());
    };
    Ok(Done::new(
        done.body,
        done.changes,
        Report::new(done.report.warnings, kept, done.report.raised, work),
    ))
}
