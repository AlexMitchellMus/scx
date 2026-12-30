// Written for solidcorex. Apache-2.0.
//! A piece of a loose edge, measured again (row `PF12554`, issue #3221; 09 §6).
//!
//! An imported edge may leave its faces over a short stretch, and its record says so of the whole edge:
//! past the ratio limit, it is a finding of the check. A Boolean that cuts the stretch away leaves pieces
//! that lie on their faces, with the whole edge's record. The record of each piece past the limit is
//! written as what the piece measurably needs ([`edge_need`], the heal's and the blend's one measure),
//! where that is proved under the limit, and then each end's vertex past the limit as what its edges
//! leave it ([`vertex_need`]). Nothing else moves, and no record goes up. A piece that still needs the
//! limit or more, or whose measure does not settle, keeps its record as it came.
//!
//! The pin grows the records of a result to its gaps and never takes one down, so its piece keeps the
//! old figure.
//!
//! Work: one pass over the edges the Boolean cut or made and their origins, a unit for each whole
//! [`PER_UNIT`] of them. Past that only for a piece past the limit: a gap search for each of its faces, and at
//! most two finishes of the body, each paid for before by what the body and the changes hold.

use scx_brep::need::{Unsettled, edge_need, reach, vertex_need};
use scx_brep::{Brep, Changes, Document, EdgeId, Origin, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::MAX_ACCURACY_RATIO;

use crate::clearance::record;
use crate::error::BooleanError;

/// The width each gap is bracketed to: this share of the limit, as the heal's.
const WIDTH: f64 = 1e-2;

/// `body`, made by `changes`, with each piece of an operand's edge recorded past the ratio limit
/// measured again (module docs).
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
pub(crate) fn measured_again(
    (body, changes): (Brep, Changes),
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Brep, Changes), BooleanError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let limit = zone * MAX_ACCURACY_RATIO;
    let past = |e: EdgeId| {
        body.edge(e)
            .is_some_and(|e| reach(e.accuracy(), res) >= limit)
    };
    let mut wide: Vec<EdgeId> = Vec::new();
    for block in changes.edges.replaced.chunks(BLOCK) {
        look(block.len(), budget, stop)?;
        wide.extend(block.iter().map(|&(e, _)| e).filter(|&e| past(e)));
    }
    for block in changes.edges.created.chunks(BLOCK) {
        look(block.len(), budget, stop)?;
        for (e, from) in block {
            if !past(*e) {
                continue;
            }
            for some in from.as_slice().chunks(BLOCK) {
                pay(some.len(), budget, stop)?;
                if some.iter().any(|o| matches!(o, Origin::Edge(_))) {
                    wide.push(*e);
                    break;
                }
            }
        }
    }
    if wide.is_empty() {
        return Ok((body, changes));
    }
    pay(size(&body, &changes), budget, stop)?;
    let mut draft = body.edit();
    let mut ends: Vec<VertexId> = Vec::new();
    for id in wide {
        let Some(e) = body.edge(id) else {
            continue;
        };
        pay(e.fins().len(), budget, stop)?;
        let need = match edge_need(e, res, WIDTH * limit, budget, stop) {
            Ok(need) => need,
            Err(Unsettled::Exhausted(x)) => return Err(x.into()),
            Err(Unsettled::Stopped) => return Err(BooleanError::Cancelled),
        };
        if let Some(need) = need.filter(|&n| n < limit)
            && let Some(edge) = draft.edge_mut(id)
        {
            scx_brep::op::rewrite(&mut edge.accuracy, record(need, zone));
            ends.extend(e.ends());
        }
    }
    if ends.is_empty() {
        return Ok((body, changes));
    }
    pay(size(&body, &changes), budget, stop)?;
    // a body that does not finish with them keeps its records
    let Ok((now, step)) = draft.finish(&doc) else {
        return Ok((body, changes));
    };
    pay(size(&now, &changes) + size(&now, &step), budget, stop)?;
    let changes = changes.then(step, &now, |o| o);
    ends.sort_unstable();
    ends.dedup();
    ends.retain(|&v| reach(now.vertex(v).and_then(scx_brep::Vertex::accuracy), res) >= limit);
    if ends.is_empty() {
        return Ok((now, changes));
    }
    now.read_stars_by(|n| pay(n, budget, stop))?;
    pay(size(&now, &changes), budget, stop)?;
    let mut draft = now.edit();
    let mut some = false;
    for v in ends {
        let Some(vertex) = now.vertex(v) else {
            continue;
        };
        pay(vertex.edges().count(), budget, stop)?;
        let was = reach(vertex.accuracy(), res);
        if let Some(need) = vertex_need(&now, v).filter(|&n| n < was)
            && let Some(vertex) = draft.vertex_mut(v)
        {
            scx_brep::op::rewrite(&mut vertex.accuracy, record(need, zone));
            some = true;
        }
    }
    if !some {
        return Ok((now, changes));
    }
    pay(size(&now, &changes), budget, stop)?;
    let Ok((made, step)) = draft.finish(&doc) else {
        return Ok((now, changes));
    };
    pay(size(&made, &changes) + size(&made, &step), budget, stop)?;
    let changes = changes.then(step, &made, |o| o);
    Ok((made, changes))
}

/// The entries passed over for one unit of the budget.
const PER_UNIT: usize = 16;

/// The most entries passed over between two looks at the stop.
const BLOCK: usize = 1024;

/// `n` entries paid for before they are read, and the stop asked.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check().map_err(|_| BooleanError::Cancelled)?;
    budget.charge(n.div_ceil(PER_UNIT) as u64)?;
    Ok(())
}

/// [`pay`] for the pass every Boolean makes: a unit for each whole [`PER_UNIT`] entries, so that one which
/// changes a few edges costs what it did.
fn look(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check().map_err(|_| BooleanError::Cancelled)?;
    budget.charge((n / PER_UNIT) as u64)?;
    Ok(())
}

/// What an edit, a finish or a composition of changes passes over at most, but for the geometry it
/// rewrites: the entities of the body and those the changes name.
fn size(body: &Brep, changes: &Changes) -> usize {
    let named = |replaced: usize, created: usize| replaced + created;
    body.faces().len()
        + body.edges().len()
        + body.vertices().len()
        + named(changes.faces.replaced.len(), changes.faces.created.len())
        + named(changes.edges.replaced.len(), changes.edges.created.len())
        + named(
            changes.vertices.replaced.len(),
            changes.vertices.created.len(),
        )
}
