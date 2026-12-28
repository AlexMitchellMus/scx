// Written for solidcorex. Apache-2.0.
//! The walls whose own seam an edge is (row PF9413), read for the pieces classification leaves on one.
//!
//! An edge names the faces beside it but not their uses of it: those are found by walking the
//! face's loops. Many lone pieces may land on seams of one face, and a face may have any number
//! of uses, so each face is walked once, when it is first asked of, and only where the edge and
//! the face's kind leave it in question (review 1355I).

use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_brep::{EdgeId, FaceId, Use};
use scx_num::budget::{Budget, Stop};
use scx_surface::Surface;

use crate::BooleanError;
use crate::geom::{Operands, Side};

/// A face's uses of one of its edges: the first two, and whether there are more.
struct Uses<'a> {
    first: Use<'a>,
    second: Option<Use<'a>>,
    more: bool,
}

/// The uses of a face by edge.
type ByEdge<'a> = BTreeMap<EdgeId, Uses<'a>>;

/// The faces of the two operands asked of so far, with their uses by edge.
pub(crate) struct SeamUses<'a> {
    ops: Operands<'a>,
    faces: BTreeMap<(Side, FaceId), ByEdge<'a>>,
}

impl<'a> SeamUses<'a> {
    /// None asked of yet.
    pub(crate) const fn new(ops: Operands<'a>) -> Self {
        Self {
            ops,
            faces: BTreeMap::new(),
        }
    }

    /// The wall of the operand on `side` whose own seam `e` is: the one face using `e`, twice, once
    /// each way, its two uses apart in its chart ([`Use::stands_apart`]), the face a cylinder's or a
    /// ring torus's, which are smooth all over. `None` for any other edge: a slit, an edge of two
    /// faces or used once, or the join of a closed spline, which may be sharp.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] or [`BooleanError::Cancelled`] in the walk of a face not asked of
    /// before, which is then not kept.
    // perf: one unit and one poll per use of each face asked of, once per face.
    pub(crate) fn wall(
        &mut self,
        side: Side,
        e: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, BooleanError> {
        let body = self.ops.of(side);
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let mut fins = edge.fins();
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            return Ok(None);
        };
        if a.face != b.face || a.sense == b.sense {
            return Ok(None);
        }
        let Some(face) = body.face(a.face) else {
            return Ok(None);
        };
        let smooth = match face.surface() {
            Surface::Cylinder(_) => true,
            Surface::Torus(t) => t.pole().is_none(),
            _ => false,
        };
        if !smooth {
            return Ok(None);
        }
        let uses = match self.faces.entry((side, a.face)) {
            Entry::Occupied(kept) => kept.into_mut(),
            Entry::Vacant(at) => at.insert(by_edge(face.uses(), budget, stop)?),
        };
        let seam = uses.get(&e).is_some_and(|u| {
            !u.more
                && u.second
                    .is_some_and(|v| v.sense() != u.first.sense() && u.first.stands_apart(v))
        });
        Ok(seam.then_some(a.face))
    }
}

/// `uses` by edge, each one polled and paid for as it comes.
fn by_edge<'a>(
    uses: impl Iterator<Item = Use<'a>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByEdge<'a>, BooleanError> {
    let mut out = ByEdge::new();
    for u in uses {
        stop.check()?;
        budget.charge(1)?;
        out.entry(u.record().edge)
            .and_modify(|at| {
                if at.second.is_none() {
                    at.second = Some(u);
                } else {
                    at.more = true;
                }
            })
            .or_insert(Uses {
                first: u,
                second: None,
                more: false,
            });
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
