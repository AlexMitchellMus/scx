// Written for solidcorex. Apache-2.0.
//! The wire: a body of one edge that no face uses.

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, RegionId, ShellRecord, VertexRecord,
};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;

use super::error::{Defect, MakeError};

/// A body of one wire edge along `curve` over `interval`, in the outside region.
///
/// # Errors
///
/// [`MakeError::Defect`] when the draft does not finish; [`MakeError::Full`].
pub fn wire(curve: &Curve, interval: Extent1d, doc: &Document) -> Result<Brep, MakeError> {
    let mut draft = Draft::new();
    let start = draft.add_vertex(VertexRecord::new(curve.point(interval.min())))?;
    let end = draft.add_vertex(VertexRecord::new(curve.point(interval.max())))?;
    let edge = draft.add_edge(EdgeGeom::new(
        EdgeShape::Curve {
            curve: curve.clone(),
            interval,
        },
        [start, end],
    ))?;
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.wires.push(edge);
    draft.add_shell(shell)?;
    match draft.finish(doc) {
        Ok((body, _)) => Ok(body),
        Err(un) => Err(MakeError::Defect(Defect::Finish(un.cause))),
    }
}
