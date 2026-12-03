// Written for solidcorex. Apache-2.0.
//! [`pocket`]: a blind cut of a planar profile into a body, to a flat floor (research 86
//! §3.1, task `FE6a`; the pin has no pocket feature).
//!
//! The profile lies in `plane`'s x, y plane and the pocket goes along `plane`'s z axis, into
//! the material, `depth` deep. A profile with holes leaves each hole standing as an island.
//! It is [`extrude_cut`](crate::extrude_cut) with a blind end, named for what it is used
//! for and with the depth as its one end condition.

use scx_boolean::NoItems;
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_num::frame::Frame;
use scx_planar::Region;

use crate::cut::{CutError, Quantity, prism_tool, size, subtract};
use crate::exit::Featured;
use crate::params::Feature;

/// A pocket: its profile, the plane the profile lies in and how deep.
#[derive(Debug, Clone, Copy)]
pub struct Pocket<'a> {
    /// The profile; its holes are islands.
    pub profile: &'a Region,
    /// Where the profile lies; `z` points into the material.
    pub plane: Frame,
    /// How deep, in mm.
    pub depth: f64,
}

/// `body` with the pocket cut: the profile extruded `depth` along `plane`'s z axis and
/// subtracted, then the contract. The input is unchanged.
///
/// # Errors
///
/// [`FeatureError::Op`](crate::FeatureError::Op) with a [`CutCause`](crate::CutCause): a
/// depth that is not finite and above the resolution at [`Stage::Params`](crate::Stage); the
/// tool's refusal at `Make` (a profile at another resolution than the document's among them);
/// the subtraction's at `Boolean`, where a pocket that removes nothing is
/// [`Misses`](crate::CutCause::Misses). [`FeatureError::Contract`](crate::FeatureError::Contract)
/// when the result fails the contract.
pub fn pocket(
    body: &Brep,
    pocket: &Pocket<'_>,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, CutError> {
    let t = tool(pocket, cx)?;
    subtract(Feature::Pocket, body, &t, cx)
}

/// The pocket's tool: the profile extruded `depth` along the plane's z axis.
pub(crate) fn tool(pocket: &Pocket<'_>, cx: &mut Cx<'_>) -> Result<Brep, CutError> {
    let f = Feature::Pocket;
    let floor = cx.doc.resolution().zone().mm();
    let depth = size(f, Quantity::Depth, pocket.depth, floor)?;
    prism_tool(f, pocket.profile, &pocket.plane, [0.0, depth], cx)
}
