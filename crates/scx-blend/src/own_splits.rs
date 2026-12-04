// Written for solidcorex. Apache-2.0.
//! The splits of one surface taken out where asked edges meet (row `PF898`, the pin's
//! `without_splits_at_picks`, pin #16654 and #23831): a Boolean leaves the
//! seams and cuts of its operands on a tube's cylinder, as edges between two faces on one
//! surface, and where such a split ends at a vertex of the chain the blend meets a corner the
//! solid does not have.
//!
//! **Where.** At a vertex two or more asked edges end at (a closed one ends there twice) whose
//! other edges are all splits, or a closed face's own seam. The splits there go and the faces
//! beside them become one ([`Draft::merge_faces`]); a vertex that leaves with two edges of one
//! curve goes too, and its two edges are one. A vertex three asked edges share stays, a corner
//! without its splits. A vertex with any other edge is a corner of the solid: its splits stay,
//! and so does a split that runs from it to a vertex whose splits go.
//!
//! **Two passes.** Whether a split can go is the merge's to say (two faces may share an edge
//! that is kept). A vertex that still has one after the first pass counts as a corner of the
//! solid, and a second pass, on the body as given, leaves its splits alone.
//!
//! **A closed face's own seam** (the face on both its sides) does not make a vertex a corner:
//! it is there for the surface, not for the solid, and it stays.
//!
//! **When not.** With a setback asked, or an ask for a chamfer or a size that varies; and where
//! two asked edges would be joined while the asks are not all of one size and section, since
//! the joined edge takes one. The body is then blended as given. The splits are not put back.
//!
//! **Beside the seam steps** ([`crate::seam_pieces`]). This one takes out edges between two
//! faces on one surface, and runs first. The other two turn the own seam of a closed face,
//! which no merge can take out: one off a chain it splits, before the blend, the other off an
//! end that was refused, after it. Both work on the body this step leaves.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Draft, EdgeId, VertexId};

use crate::Size;
use crate::corner::BlendOptions;
use crate::plan::BlendAsk;

/// The body without the splits where its asks meet, its changes, and the asks on it.
pub(crate) struct Clean {
    /// The body without them.
    pub body: Brep,
    /// What taking them out changed.
    pub changes: Changes,
    /// The asks on it, without those whose every edge was joined into another ask's.
    pub asks: Vec<BlendAsk>,
    /// The place of each of `asks` among the asks given.
    pub places: Vec<usize>,
}

/// [`Clean`] for `asks` on `body`; `None` where no split comes out (module docs).
pub(crate) fn out(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &Cx<'_>,
) -> Option<Clean> {
    let constant = |a: &BlendAsk| matches!(a.size, Size::Radius(_) | Size::ChordWidth(_));
    if !opts.setbacks.is_empty() || !asks.iter().all(constant) {
        return None;
    }
    let picks: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let mut ends: BTreeMap<VertexId, usize> = BTreeMap::new();
    for &e in &picks {
        for v in body.edge(e)?.ends() {
            *ends.entry(v).or_default() += 1;
        }
    }
    ends.retain(|_, n| *n >= 2);
    // the edges not asked at each, `None` where one of them is an edge of the solid
    let mut splits: BTreeMap<VertexId, Option<Vec<EdgeId>>> = BTreeMap::new();
    for &v in ends.keys() {
        splits.insert(v, splits_at(body, v, &picks));
    }
    let mut at: BTreeSet<VertexId> = splits
        .iter()
        .filter(|(_, s)| s.is_some())
        .map(|(v, _)| *v)
        .collect();
    for _ in 0..2 {
        let free = free_at(body, &splits, &at);
        if free.is_empty() {
            return None;
        }
        let kept: BTreeSet<EdgeId> = body
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|e| !free.contains(e))
            .collect();
        let mut draft = body.edit();
        draft.merge_faces(&kept, cx.doc).ok()?;
        let held: Vec<VertexId> = at
            .iter()
            .copied()
            .filter(|v| {
                splits.get(v).into_iter().flatten().flatten().any(|e| {
                    free.contains(e) && draft.edge(*e).is_some_and(|e| !own_seam(e.fins()))
                })
            })
            .collect();
        if held.is_empty() {
            return joined(draft, asks, &at, cx);
        }
        for v in held {
            at.remove(&v);
        }
    }
    None
}

/// The edges at `v` that are not asked and lie between two faces on one surface; `None` where
/// another edge not asked ends there that is not a closed face's own seam.
fn splits_at(body: &Brep, v: VertexId, picks: &BTreeSet<EdgeId>) -> Option<Vec<EdgeId>> {
    let mut out = Vec::new();
    for e in body.vertex(v)?.edges() {
        if picks.contains(&e.id()) || own_seam(e.fins()) {
            continue;
        }
        let mut faces = e.fins().map(|f| body.face(f.face));
        let (Some(Some(a)), Some(Some(b)), None) = (faces.next(), faces.next(), faces.next())
        else {
            return None;
        };
        if a.surface() != b.surface() {
            return None;
        }
        out.push(e.id());
    }
    Some(out)
}

/// Whether the edge of `fins` has one face on both its sides.
fn own_seam(mut fins: impl Iterator<Item = scx_brep::Fin>) -> bool {
    matches!((fins.next(), fins.next(), fins.next()), (Some(a), Some(b), None) if a.face == b.face)
}

/// The splits at the vertices `at`, less those that run to a vertex asked edges meet at whose
/// splits stay.
fn free_at(
    body: &Brep,
    splits: &BTreeMap<VertexId, Option<Vec<EdgeId>>>,
    at: &BTreeSet<VertexId>,
) -> BTreeSet<EdgeId> {
    let stays = |v: &VertexId| splits.contains_key(v) && !at.contains(v);
    at.iter()
        .filter_map(|v| splits.get(v)?.as_ref())
        .flatten()
        .copied()
        .filter(|e| body.edge(*e).is_some_and(|e| !e.ends().iter().any(stays)))
        .collect()
}

/// `draft` with the vertices `at` gone that its merges left redundant, finished, and `asks` on
/// it; `None` where asked edges are joined that are not all of one size and section.
fn joined(
    mut draft: Draft,
    asks: &[BlendAsk],
    at: &BTreeSet<VertexId>,
    cx: &Cx<'_>,
) -> Option<Clean> {
    let none = BTreeSet::new();
    let mut gone: BTreeSet<EdgeId> = BTreeSet::new();
    for &v in at {
        // a vertex that stays is refused, and the draft is as it was
        if let Ok(j) = draft.join_edges_at(v, &none) {
            gone.insert(j.absorbed);
        }
    }
    let one = asks
        .windows(2)
        .all(|w| matches!(w, [a, b] if a.size == b.size && a.section == b.section));
    if !gone.is_empty() && !one {
        return None;
    }
    let (body, changes) = draft.finish(cx.doc).ok()?;
    let mut left = Vec::with_capacity(asks.len());
    let mut places = Vec::with_capacity(asks.len());
    for (i, a) in asks.iter().enumerate() {
        let edges: Vec<EdgeId> = a
            .edges
            .iter()
            .copied()
            .filter(|e| !gone.contains(e))
            .collect();
        // an ask of no edge is the plan's to refuse
        if edges.is_empty() && !a.edges.is_empty() {
            continue;
        }
        places.push(i);
        left.push(BlendAsk {
            edges,
            size: a.size.clone(),
            section: a.section,
        });
    }
    Some(Clean {
        body,
        changes,
        asks: left,
        places,
    })
}

#[cfg(test)]
mod tests;
