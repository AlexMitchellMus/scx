// Written for solidcorex. Apache-2.0.
//! [`extrude_cut`]: a planar profile extruded as a tool and subtracted, with the end
//! conditions a sketch cut has (research 86 §3.1, task `FE6a`; the pin has no such feature).
//!
//! The profile lies in `plane`'s x, y plane; the cut runs along `plane`'s z axis (forward)
//! and against it (backward) as the [`Extent`] says. Nothing is cut outside the extent.

use scx_boolean::NoItems;
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_num::frame::Frame;
use scx_planar::Region;

use crate::cut::{CutError, Quantity, prism_tool, size, span_along, subtract};
use crate::exit::Featured;
use crate::params::Feature;

/// How far the cut runs from the profile's plane (lengths in mm).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Extent {
    /// Forward `depth`.
    Blind(f64),
    /// `total` across the plane, half each way.
    Symmetric(f64),
    /// `forward` along the plane's z and `backward` against it.
    Both {
        /// How far along z.
        forward: f64,
        /// How far against z.
        backward: f64,
    },
    /// Forward, out of the body's far side.
    Through,
    /// Both ways, out of the body on both sides.
    ThroughBoth,
}

/// An extruded cut: the profile, its plane and how far it runs.
#[derive(Debug, Clone, Copy)]
pub struct ExtrudeCut<'a> {
    /// The profile; its holes are left standing.
    pub profile: &'a Region,
    /// Where the profile lies; forward is `z`.
    pub plane: Frame,
    /// How far.
    pub extent: Extent,
}

/// `body` with the profile cut through `extent`: one extruded tool, one subtraction, then
/// the contract. A cut that parts the body leaves its pieces in one result. The input is
/// unchanged.
///
/// # Errors
///
/// As [`pocket`](crate::pocket()): a length of the extent that is not finite and above the
/// resolution, and an unbounded body for the through ends, at `Params`; the tool's refusal
/// at `Make`; the subtraction's at `Boolean`, with a cut that removes nothing as
/// [`Misses`](crate::CutCause::Misses); the contract's.
pub fn extrude_cut(
    body: &Brep,
    cut: &ExtrudeCut<'_>,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, CutError> {
    let t = tool(body, cut, cx)?;
    subtract(Feature::ExtrudeCut, body, &t, cx)
}

/// The cut's tool against `body`: the profile extruded over the extent, the through ends
/// reaching out of `body`'s box.
pub(crate) fn tool(body: &Brep, cut: &ExtrudeCut<'_>, cx: &mut Cx<'_>) -> Result<Brep, CutError> {
    let f = Feature::ExtrudeCut;
    let floor = cx.doc.resolution().zone().mm();
    let len = |v| size(f, Quantity::Extent, v, floor);
    let far = || span_along(f, body, cut.plane.origin(), cut.plane.z(), floor);
    let span = match cut.extent {
        Extent::Blind(d) => [0.0, len(d)?],
        Extent::Symmetric(t) => {
            let h = 0.5 * len(t)?;
            [-h, h]
        }
        Extent::Both { forward, backward } => [-len(backward)?, len(forward)?],
        Extent::Through => [0.0, far()?.1],
        Extent::ThroughBoth => {
            let (behind, ahead) = far()?;
            [-behind, ahead]
        }
    };
    prism_tool(f, cut.profile, &cut.plane, span, cx)
}
