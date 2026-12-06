// Written for solidcorex. Apache-2.0.
//! The rig's body records opened as scx bodies.

use scx_brep::op::Cx;
use scx_import_sc::record::Brep as Record;
use scx_import_sc::{Opened, Trust, Value};

use crate::Land;

/// The traced record `tree` (a `b<n>` of a case's bodies, as scx-import-sc's value tree)
/// opened exactly ([`Trust::Exact`], as the rig reads a trusted record): the body and where
/// each record entity went, so a traced pick by record index names its scx entity.
///
/// # Errors
///
/// [`Land::Input`] where the tree is not a record or the record does not open.
pub fn open(tree: &Value, cx: &mut Cx<'_>) -> Result<Opened, Land> {
    let r = Record::from_value(tree).map_err(|e| Land::Input(format!("record: {e}")))?;
    scx_import_sc::open(&r, Trust::Exact, cx).map_err(|e| Land::Input(format!("open: {e}")))
}
