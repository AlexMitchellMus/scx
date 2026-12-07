// Written for solidcorex. Apache-2.0.
//! Tightening wide accuracies (the pin's `heal::bad_gaps::tighten_wide_tolerances`, PR
//! #25309, which its heal runs last): an imported edge can record an accuracy at or past
//! the ratio limit (09 §6, [`MAX_ACCURACY_RATIO`] zones) although its curve and uses fit a
//! much thinner tube. The full check finds such an edge ([`scx_check::Finding::WideEdge`]),
//! and its end vertices with it. Each is given the accuracy its stored geometry measurably
//! needs, where that is under the limit. Every curve, pcurve, surface and point stays as it
//! is; only accuracies go down.
//!
//! **Edges** in id order, each at or past the limit, with a curve:
//!
//! - each face it bounds: the smaller certified upper bound of the curve's gap from the
//!   face's whole surface ([`curve_surface_gap`]) and the gap of a use's lift from the curve
//!   ([`pcurve_edge_gap`]: the lift lies in the face). These are the check's two answers to
//!   "the edge lies on the face" (scx-check `gaps`), each bracketed to [`WIDTH`] times the
//!   limit, as the pin's `certified_edge_face_gap(limit / 100)`;
//! - each end: the curve's end against its vertex ([`vertex_curve_gap`]) is held by the two
//!   reaches added (09 §3), so the edge needs what the vertex's reach leaves of that gap;
//! - at least the zone.
//!
//! The largest of these, recorded `Measured`, is kept when it is under the limit and under
//! the edge's reach, and the body with it finishes. A gap that does not settle (a budget
//! stop, a procedural face) leaves the edge as it is, as the pin's `continue` does. The
//! pin's own terms that scx does not have: its trim gap (the use's lift from the curve is
//! held by the use's own bound, which is not changed), its face tolerances (scx faces
//! record none) and its `Invariant 5` (vertex at least each edge: scx adds the reaches).
//!
//! **Clearance**: a thinner tube can leave the neighbourhood of a
//! wide vertex elsewhere (scx-check `tube`: an edge near an anchor's reach is excused), so
//! each vertex still wide and proved clear on the input is asked again on the body with
//! the edge ([`scx_check::tube_clearance`]); an edge that would leave one unclear is left
//! as it is. The pin does not ask this.
//!
//! **Vertices** at an end of a tightened edge, at or past the limit: each curve end at the
//! vertex against its point, less that edge's reach (with the tightened ones), and at least
//! the zone. Kept when under the limit and under the vertex's reach, and the body with it
//! finishes (which proves every use's end against it). A vertex at a collapsed edge, or
//! with a use that collapses to a point, is left as it is: those uses are held by the
//! vertex's reach too.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Draft, EdgeId, EdgeShape, Entity, FaceId, UseGeom, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::MAX_ACCURACY_RATIO;
use scx_surface::{Aim, curve_surface_gap, pcurve_edge_gap, vertex_curve_gap};

use crate::error::RepairError;
use crate::heal::reach;
use crate::hold::measured;

/// The width each gap is bracketed to: this times the limit (the pin's `limit / 100`).
const WIDTH: f64 = 1e-2;

/// What the tightening did: the body and its changes.
pub(crate) struct Tightened {
    pub(crate) body: Brep,
    pub(crate) changes: Changes,
}

/// The reach `e` needs on its stored geometry, its ends held by their vertices' reaches;
/// `None` when a gap does not settle.
fn edge_need(body: &Brep, e: EdgeId, width: f64, budget: &mut Budget, stop: &Stop) -> Option<f64> {
    let res = body.resolution();
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let aim = Aim::Width(width);
    let mut faces: BTreeMap<FaceId, f64> = BTreeMap::new();
    for u in edge.uses() {
        let surface = u.face().surface();
        let through_use = match u.geom() {
            UseGeom::Pcurve { curve: pc, .. } => {
                pcurve_edge_gap(surface, pc, curve, interval, aim, budget, stop)
                    .ok()
                    .map(|b| b.upper())
            }
            UseGeom::Point(_) => None,
        };
        let best = faces.entry(u.face().id()).or_insert(f64::INFINITY);
        if let Some(g) = through_use {
            *best = best.min(g);
        }
    }
    let mut need = res.zone().mm();
    for (&f, &through_use) in &faces {
        let surface = body.face(f)?.surface();
        let whole = curve_surface_gap(curve, interval, surface, aim, budget, stop)
            .ok()
            .map(|b| b.upper());
        let g = whole.map_or(through_use, |w| w.min(through_use));
        if !g.is_finite() {
            return None;
        }
        need = need.max(g);
    }
    for (v, at) in [(edge.start(), interval.min()), (edge.end(), interval.max())] {
        let gap = vertex_curve_gap(v.point(), curve, at).ok()?.upper();
        need = need.max(gap - reach(v.accuracy(), res));
    }
    need.is_finite().then_some(need)
}

/// The reach `v` needs: each curve end at it, less its edge's reach in `body`.
fn vertex_need(body: &Brep, v: VertexId) -> Option<f64> {
    let res = body.resolution();
    let vx = body.vertex(v)?;
    let p = vx.point();
    let mut need = res.zone().mm();
    for e in vx.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        if e.uses().any(|u| matches!(u.geom(), UseGeom::Point(_))) {
            return None;
        }
        let re = reach(e.accuracy(), res);
        let [s, t] = e.ends();
        for (end, at) in [(s, interval.min()), (t, interval.max())] {
            if end == v {
                need = need.max(vertex_curve_gap(p, curve, at).ok()?.upper() - re);
            }
        }
    }
    need.is_finite().then_some(need)
}

/// Whether every vertex of `clear` is still proved clear on `body`.
fn still_clear(body: &Brep, clear: &[VertexId], cx: &mut Cx<'_>) -> Result<bool, RepairError> {
    for &v in clear {
        let found = scx_check::tube_clearance(body, Entity::Vertex(v), cx).map_err(checked)?;
        if !found.is_clean() {
            return Ok(false);
        }
    }
    Ok(true)
}

fn checked(e: scx_check::CheckError) -> RepairError {
    match e {
        scx_check::CheckError::Exhausted { .. } => RepairError::Exhausted { item: 0, work: 0 },
        _ => RepairError::Cancelled,
    }
}

fn finished(d: &Draft, cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    d.clone().finish(cx.doc).ok()
}

/// The finished body of the last edit kept, with its changes, and the items kept.
type Kept<T> = (Option<(Brep, Changes)>, Vec<T>);

/// The edits of `planned` kept on `d`: all at once when the body with them all finishes and
/// `accept`s, else each on its own in order (an item read only from the input, so one pass
/// is the fixpoint); the finished body of the last kept, and the items kept.
fn keep<T: Copy>(
    d: &mut Draft,
    planned: &[T],
    write: impl Fn(&mut Draft, T) -> Option<()>,
    mut accept: impl FnMut(&Brep, &mut Cx<'_>) -> Result<bool, RepairError>,
    cx: &mut Cx<'_>,
) -> Result<Kept<T>, RepairError> {
    let mut trial = d.clone();
    let all = planned.iter().all(|&t| write(&mut trial, t).is_some());
    if all
        && let Some(done) = finished(&trial, cx)
        && accept(&done.0, cx)?
    {
        *d = trial;
        return Ok((Some(done), planned.to_vec()));
    }
    let (mut last, mut kept) = (None, Vec::new());
    for &t in planned {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let mut trial = d.clone();
        if write(&mut trial, t).is_none() {
            continue;
        }
        let Some(done) = finished(&trial, cx) else {
            continue;
        };
        if !accept(&done.0, cx)? {
            continue;
        }
        *d = trial;
        last = Some(done);
        kept.push(t);
    }
    Ok((last, kept))
}

/// `body` with its wide edges and their wide end vertices tightened (see the
/// [module](self)); `None` when nothing is.
///
/// # Errors
///
/// [`RepairError::Exhausted`] or [`RepairError::Cancelled`] from the clearance search.
pub(crate) fn tighten_wide(
    body: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Tightened>, RepairError> {
    let res = body.resolution();
    let limit = res.zone().mm() * MAX_ACCURACY_RATIO;
    let wide_edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| reach(e.accuracy(), res) >= limit)
        .map(scx_brep::Edge::id)
        .collect();
    if wide_edges.is_empty() {
        return Ok(None);
    }
    let mut planned = Vec::new();
    for e in wide_edges {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let Some(need) = edge_need(body, e, WIDTH * limit, budget, cx.stop) else {
            continue;
        };
        if need < limit && need < reach(body.edge(e).and_then(scx_brep::Edge::accuracy), res) {
            planned.push((e, need));
        }
    }
    if planned.is_empty() {
        return Ok(None);
    }
    // perf: one clearance search per wide vertex here and per body tried below (one, unless
    // the edits together are refused); only a body with a wide edge pays it.
    let mut clear = Vec::new();
    for v in body.vertices() {
        if reach(v.accuracy(), res) >= limit
            && scx_check::tube_clearance(body, Entity::Vertex(v.id()), cx)
                .map_err(checked)?
                .is_clean()
        {
            clear.push(v.id());
        }
    }
    let mut d = body.edit();
    let write_edge = |d: &mut Draft, (e, need): (EdgeId, f64)| {
        d.edge_mut(e)?.accuracy = measured(need);
        Some(())
    };
    let (last, kept) = keep(
        &mut d,
        &planned,
        write_edge,
        |b, cx| still_clear(b, &clear, cx),
        cx,
    )?;
    let Some(mut last) = last else {
        return Ok(None);
    };
    let ends: BTreeSet<VertexId> = kept
        .iter()
        .filter_map(|&(e, _)| body.edge(e).map(scx_brep::Edge::ends))
        .flatten()
        .collect();
    let mut vertices = Vec::new();
    for v in ends {
        let Some(vx) = last.0.vertex(v) else {
            continue;
        };
        let rv = reach(vx.accuracy(), res);
        if rv < limit {
            continue;
        }
        if let Some(need) = vertex_need(&last.0, v).filter(|&n| n < limit && n < rv) {
            vertices.push((v, need));
        }
    }
    let write_vertex = |d: &mut Draft, (v, need): (VertexId, f64)| {
        d.vertex_mut(v)?.accuracy = measured(need);
        Some(())
    };
    if let (Some(done), _) = keep(&mut d, &vertices, write_vertex, |_, _| Ok(true), cx)? {
        last = done;
    }
    Ok(Some(Tightened {
        body: last.0,
        changes: last.1,
    }))
}
