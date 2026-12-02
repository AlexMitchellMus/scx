// Written for solidcorex. Apache-2.0.
//! The import-time heal (PT29, the pin's `step_in/checks.rs`): a built body the import check
//! faults is healed (`scx_repair::heal`, failing items skipped) and checked again; the healed
//! body is kept only when it has fewer findings and no more undecided checks, and the file
//! entities' lists follow the heal's changes.

use scx_brep::op::Cx;
use scx_brep::{EntityChanges, Tracked};
use scx_check::Scope;
use scx_repair::{OnItemFailure, heal};

use crate::import::{Built, Note};

/// `b`, healed where its import check found faults and the heal leaves fewer.
pub(crate) fn healed(mut b: Built, cx: &mut Cx<'_>) -> Built {
    if b.findings.list.is_empty() {
        return b;
    }
    let Ok(done) = heal(&b.body, OnItemFailure::Skip, cx) else {
        return b;
    };
    if done.changes.is_empty() {
        return b;
    }
    let Ok(findings) = scx_check::check(&done.body, cx, Scope::Import) else {
        return b;
    };
    let (before, after) = (b.findings.list.len(), findings.list.len());
    if after >= before || findings.undecided.len() > b.findings.undecided.len() {
        return b;
    }
    b.faces = follow(&done.changes.faces, b.faces);
    b.edges = follow(&done.changes.edges, b.edges);
    b.vertices = follow(&done.changes.vertices, b.vertices);
    b.body = done.body;
    b.findings = findings;
    b.notes.push(Note::Healed { before, after });
    b
}

/// Each file entity's body entities after `changes`: a removed one goes, an absorbed one is
/// its survivor, a split one each of its pieces.
fn follow<I: Tracked>(changes: &EntityChanges<I>, list: Vec<(u64, I)>) -> Vec<(u64, I)> {
    let mut out = Vec::with_capacity(list.len());
    for (entity, id) in list {
        if changes.removed.binary_search(&id).is_ok() {
            continue;
        }
        if let Some(m) = changes.merged.iter().find(|m| m.absorbed.contains(&id)) {
            out.push((entity, m.survivor));
        } else if let Some(s) = changes.split_of(id) {
            out.extend(s.pieces.iter().map(|&p| (entity, p)));
        } else {
            out.push((entity, id));
        }
    }
    out.dedup();
    out
}
