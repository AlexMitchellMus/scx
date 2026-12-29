// Written for solidcorex. Apache-2.0.
//! A merged group that covers its whole surface, its pieces held in frames of their own: the
//! seam its face keeps, chosen from the group's edges before its loops are walked (PF11801).
//!
//! Two halves of a ball, each its own turn, close it. Each turn starts its ball's angle at its
//! own first side, so the pieces share no uv and no twin shows by its places that it lies a
//! period from the other ([`super::Seams::KeptOnNet`] reads that of pieces in one frame).
//! Walked across every edge inside, such a group keeps no loop but its passes of the poles.
//!
//! The pin merges the pieces and puts the surface's own seam back across the face
//! (`complete_merged_face_seam`). Here the seam is made of edges the group already has, which are
//! exact: a run of edges inside from the survivor's one pole to its other, the shortest, and one
//! along the survivor's own seam line before any other. The walk keeps them as slits, each used
//! both ways, and the exact writer places their two uses a period apart, wherever round the
//! surface they lie, as it does for [`handles`](super::handles).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};

use super::{at_period_seam, inside, is_collapsed, use_mid};
use crate::error::BooleanError;
use crate::imprint::Imprint;

/// The slits of the group `faces`, which covers the whole of its surface ([`super::closes_whole`]),
/// from pole to pole of `survivor`'s surface; `None` where its pieces do not
/// pass two poles, or no run of edges inside joins them.
///
/// # Errors
///
/// [`BooleanError::Exhausted`]: a unit for each edge inside, before the search;
/// [`BooleanError::Cancelled`].
pub(super) fn slits(
    m: &Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<EdgeId>>, BooleanError> {
    let inner = inside(m, faces);
    stop.check()?;
    budget.charge(inner.len() as u64)?;
    let Some(Poles { ends, on_line }) = poles(m, faces, survivor) else {
        return Ok(None);
    };
    let line: Vec<EdgeId> = inner
        .iter()
        .copied()
        .filter(|e| on_line.contains(e))
        .collect();
    Ok(run(m, &line, ends).or_else(|| run(m, &inner, ends)))
}

/// What the pieces say of the survivor's surface.
struct Poles {
    /// The vertices at its two poles, one axis for every piece's frame: each passes a pole along a
    /// collapsed edge.
    ends: [VertexId; 2],
    /// The edges on its seam line, by the pieces written in its own uv.
    on_line: BTreeSet<EdgeId>,
}

fn poles(m: &Imprint, faces: &[FaceId], survivor: FaceId) -> Option<Poles> {
    let survivor = m.draft.face(survivor)?;
    let surface = survivor.surface();
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    let mut on_line: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces {
        let view = m.draft.face(f)?;
        let own = view.surface() == surface;
        for u in view.record().loops.iter().flat_map(|l| &l.uses) {
            if is_collapsed(m, u.edge) {
                ends.insert(m.draft.edge(u.edge)?.geometry().ends[0]);
            } else if own && use_mid(&u.geom).is_some_and(|p| at_period_seam(surface, p)) {
                on_line.insert(u.edge);
            }
        }
    }
    let ends = ends.into_iter().collect::<Vec<_>>().try_into().ok()?;
    Some(Poles { ends, on_line })
}

/// The shortest run of `edges` between two vertices, searched breadth first in the edges' order.
fn run(m: &Imprint, edges: &[EdgeId], [from, to]: [VertexId; 2]) -> Option<Vec<EdgeId>> {
    let mut beside: BTreeMap<VertexId, Vec<(EdgeId, VertexId)>> = BTreeMap::new();
    for &e in edges {
        let [a, b] = m.draft.edge(e)?.geometry().ends;
        beside.entry(a).or_default().push((e, b));
        beside.entry(b).or_default().push((e, a));
    }
    // The edge each vertex was reached by, and from where.
    let mut came: BTreeMap<VertexId, (EdgeId, VertexId)> = BTreeMap::new();
    let mut next = VecDeque::from([from]);
    while let Some(v) = next.pop_front() {
        for &(e, w) in beside.get(&v).into_iter().flatten() {
            if w != from && !came.contains_key(&w) {
                came.insert(w, (e, v));
                next.push_back(w);
            }
        }
    }
    let mut path = Vec::new();
    let mut at = to;
    while at != from {
        let &(e, v) = came.get(&at)?;
        path.push(e);
        at = v;
    }
    Some(path)
}
