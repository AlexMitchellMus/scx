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
//! perf: one pass over the edges the Boolean cut or made; past that only for a piece past the limit, a
//! gap search for each of its faces and one finish of the body.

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
    let cut = changes.edges.replaced.iter().map(|&(e, _)| e);
    let made = changes.edges.created.iter().filter_map(|(e, from)| {
        let piece = from.as_slice().iter().any(|o| matches!(o, Origin::Edge(_)));
        piece.then_some(*e)
    });
    let wide: Vec<EdgeId> = cut
        .chain(made)
        .filter(|&e| {
            body.edge(e)
                .is_some_and(|e| reach(e.accuracy(), res) >= limit)
        })
        .collect();
    if wide.is_empty() {
        return Ok((body, changes));
    }
    let mut draft = body.edit();
    let mut ends: Vec<VertexId> = Vec::new();
    for id in wide {
        let Some(e) = body.edge(id) else {
            continue;
        };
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
    // a body that does not finish with them keeps its records
    let Ok((now, step)) = draft.finish(&doc) else {
        return Ok((body, changes));
    };
    let changes = changes.then(step, &now, |o| o);
    ends.sort_unstable();
    ends.dedup();
    let mut draft = now.edit();
    let mut some = false;
    for v in ends {
        let was = reach(now.vertex(v).and_then(scx_brep::Vertex::accuracy), res);
        if was >= limit
            && let Some(need) = vertex_need(&now, v).filter(|&n| n < was)
            && let Some(vertex) = draft.vertex_mut(v)
        {
            scx_brep::op::rewrite(&mut vertex.accuracy, record(need, zone));
            some = true;
        }
    }
    if !some {
        return Ok((now, changes));
    }
    let Ok((made, step)) = draft.finish(&doc) else {
        return Ok((now, changes));
    };
    let changes = changes.then(step, &made, |o| o);
    Ok((made, changes))
}
