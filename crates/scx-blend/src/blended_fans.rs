// Written for solidcorex. Apache-2.0.
//! A blended edge's end vertex where the body touches itself, split into one vertex per fan
//! of faces before the blend and joined again after it (row `PF1564`; the pin's
//! `parameters_split_blended_vertex_fans` and `join_blended_vertex_fans`, the fork's
//! `SmFilletExecutive::SplitBlendedVertexFans` / `JoinBlendedVertexFans`, WR-665).
//!
//! **Split.** Each asked edge's two end vertices, once each and not one made here, are split
//! by their fans ([`scx_local::split_vertex_fans`]). A vertex with one fan is left as it is.
//! So each fan's corner is planned on its own: on two cubes' worth of material that touch
//! along one point (the pin's `issue_2088` up-down squares), an edge of one fan ends square on
//! that fan's faces and does not meet the other fan's.
//!
//! **A touch along an edge** (scx#1346). Two blocks that touch along an edge share it, an edge of
//! four faces, so the fans at its ends hold together by it. Where an asked edge ends at one, that
//! edge is split first, into one for each side ([`scx_local::split_touching_edge`]): across the
//! material where the asked edges ending there are convex, so that each block is blended as if it
//! stood alone, across the space where they are concave, whose rounds fill it. It is left as it
//! is where an asked edge there is neither, or two differ, and where its sides do not come apart.
//! After the blend the two are one edge again over the stretch both still have
//! ([`scx_local::join_touching_edges`]).
//!
//! **Join.** After the blend, the vertices of the result still at a split point (within their
//! own reach of it: the zone, or a recorded accuracy past it) are joined into the first of
//! them ([`scx_local::join_vertex_fans`]). Where the blend took the point away, none is left.
//!
//! The split and the join change no geometry. Their changes are composed with the blend's,
//! so the result's changes are told from the body as given.
//!
//! **Differences from the pin.** A vertex is split only where its edges, joined through the
//! faces they share, fall into two groups or more. A face that touches itself at the vertex
//! (its loop passing it in two fans) joins them into one group, and that vertex is left as
//! it is; the pin's split cuts it.
//!
//! **Seam run-ons.** As the pin, the edges that continue an asked edge across a seam's vertex
//! (`parameters_runs_on_across_seams`, added to the edge list before the split; scx's
//! `insert::runs_on_across_seams`) have their ends split too, so a run-on's far end where the
//! body touches itself is split as an asked edge's is.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, VertexId};
use scx_local::TouchSide;
use scx_num::budget::Exhausted;
use scx_num::cert::Recorded;
use scx_num::vector3d::Point3;

use crate::error::PlanError;
use crate::plan::{Bend, BlendAsk, Character};
use crate::{Blended, InsertError};

/// The body with its asked edges' ends split by their fans, what that changed, and the
/// points split.
pub(crate) struct Split {
    /// The body split.
    pub body: Brep,
    /// What the split changed.
    pub changes: Changes,
    /// The point of each vertex split, in order.
    pub points: Vec<Point3>,
    /// The edges split along a touch.
    pub touches: Vec<Touch>,
}

/// An edge the body touched itself along, split.
pub(crate) struct Touch {
    /// The asked edge's end it was split for.
    vertex: VertexId,
    /// The edges it is now, one a side.
    edges: Vec<EdgeId>,
}

impl Split {
    /// `before`, then the edit of its body that gave `done`.
    fn then(before: Option<Self>, done: scx_brep::op::Done<scx_local::NoItems>) -> Self {
        match before {
            None => Self {
                body: done.body,
                changes: done.changes,
                points: Vec::new(),
                touches: Vec::new(),
            },
            Some(s) => Self {
                changes: s.changes.then(done.changes, &done.body, |o| o),
                body: done.body,
                ..s
            },
        }
    }
}

/// The edges of more than two faces at the ends of the asked edges, none of them asked, each with
/// the end and the side of the touch that stays whole (module docs). An asked edge's bend is read
/// as the plan reads it; one not read gives no side, and the plan refuses it by name.
fn touching(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<EdgeId, (VertexId, TouchSide)>, InsertError> {
    let mut out: BTreeMap<EdgeId, Option<(VertexId, TouchSide)>> = BTreeMap::new();
    let asked = |e: EdgeId| asks.iter().any(|a| a.edges.contains(&e));
    let mut budget = cx.budget();
    for (e, size) in (asks.iter()).flat_map(|a| a.edges.iter().map(|&e| (e, a.size.scale().mm()))) {
        let Some(edge) = body.edge(e) else { continue };
        let ends: BTreeSet<VertexId> = edge.ends().into_iter().collect();
        let near: Vec<(EdgeId, VertexId)> = ends
            .into_iter()
            .flat_map(|v| {
                let at = body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
                at.filter(|g| g.fins().len() >= 4).map(move |g| (g.id(), v))
            })
            .filter(|&(g, _)| !asked(g))
            .collect();
        if near.is_empty() {
            continue;
        }
        let side = match crate::plan::character(body, e, size, &mut budget, cx.stop) {
            Ok(Character::Sharp(Bend::Convex)) => Some(TouchSide::Material),
            Ok(Character::Sharp(Bend::Concave)) => Some(TouchSide::Void),
            Err(PlanError::Stopped) => return Err(InsertError::Plan(PlanError::Stopped)),
            Ok(Character::Smooth) | Err(_) => None,
        };
        for (g, v) in near {
            out.entry(g)
                .and_modify(|was| *was = was.filter(|w| Some(w.1) == side))
                .or_insert_with(|| side.map(|s| (v, s)));
        }
    }
    // perf: a read edge's faces and their bend, at a touch alone
    cx.scratch.note_charged(budget.used());
    Ok((out.into_iter())
        .filter_map(|(e, at)| Some((e, at?)))
        .collect())
}

/// [`Split`] of `body` for `asks`: `None` where no end vertex has more than one fan, nor an edge
/// of a touch (module docs).
///
/// # Errors
///
/// [`InsertError::Fans`] where a split is refused or unsupported.
pub(crate) fn split(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Split>, InsertError> {
    let mut done: BTreeSet<VertexId> = BTreeSet::new();
    let mut out: Option<Split> = None;
    // (#2864) the edges an asked edge runs on into across a seam's vertex, whose far ends
    // the pin splits too: it adds them to the edge list before its split
    // perf: the seam walk runs here and again before the plan (SD46's walk, topology, knot
    // reads and one tangent test per end of each asked edge)
    let ran = crate::insert::runs_on_across_seams(body, asks)?;
    let asks = ran.as_deref().unwrap_or(asks);
    // perf: the edges at each asked edge's ends counted for their faces; a split only at a touch
    for (edge, (vertex, side)) in touching(body, asks, cx)? {
        let on = out.as_ref().map_or(body, |s| &s.body);
        let Some(split) = scx_local::split_touching_edge(on, edge, side, cx)
            .map_err(|cause| InsertError::Fans { vertex, cause })?
        else {
            continue;
        };
        let points: Vec<Point3> = (split.made.iter())
            .filter_map(|&v| split.done.body.vertex(v).map(scx_brep::Vertex::point))
            .collect();
        done.extend(split.made);
        let next = Split::then(out.take(), split.done);
        let s = out.insert(next);
        s.points.extend(points);
        s.touches.push(Touch {
            vertex,
            edges: split.edges,
        });
    }
    for &e in asks.iter().flat_map(|a| &a.edges) {
        let ends = match body.edge(e) {
            Some(edge) => edge.geometry().ends,
            // an edge not in the body: the plan refuses it by name
            None => continue,
        };
        for v in ends {
            if !done.insert(v) {
                continue;
            }
            let on = out.as_ref().map_or(body, |s| &s.body);
            // one fan (or a wire edge, or fans sharing an edge): nothing to split, read
            // before the split's draft is made
            if !may_split(on, v) {
                continue;
            }
            let split = scx_local::split_vertex_fans(on, v, cx)
                .map_err(|cause| InsertError::Fans { vertex: v, cause })?;
            if split.made.is_empty() {
                continue;
            }
            let point = on.vertex(v).map(scx_brep::Vertex::point);
            done.extend(split.made.iter().copied());
            let scx_local::FansSplit { done: d, .. } = split;
            let next = Split::then(out.take(), d);
            let s = out.insert(next);
            s.points.extend(point);
        }
    }
    Ok(out)
}

/// Whether `v` has more than one fan, read without a draft: its edges, joined where they
/// bound one face, are not all one group. Edges of one fan are joined through the face
/// corners between them, so two groups are two fans. A face that touches itself at the vertex
/// joins its fans into one group here, and is not split (module docs).
fn may_split(body: &Brep, v: VertexId) -> bool {
    let Some(vertex) = body.vertex(v) else {
        return false;
    };
    let mut faces: Vec<BTreeSet<FaceId>> = Vec::new();
    for e in vertex.edges() {
        let fs: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        if fs.is_empty() {
            // a wire edge: the split leaves the vertex
            return false;
        }
        faces.push(fs);
    }
    // the edges reached from the first through the faces they share; one left over is
    // another fan's
    let Some((first, mut rest)) = faces.split_first().map(|(f, r)| (f.clone(), r.to_vec())) else {
        return false;
    };
    let mut reached = first;
    loop {
        let before = rest.len();
        rest.retain(|fs| {
            if reached.is_disjoint(fs) {
                return true;
            }
            reached.extend(fs.iter().copied());
            false
        });
        if rest.is_empty() {
            return false;
        }
        if rest.len() == before {
            return true;
        }
    }
}

/// The edges `e` is after the edits `changes` that made `body`.
fn now(e: EdgeId, changes: &Changes, body: &Brep) -> Vec<EdgeId> {
    let into = (changes.edges.merged.iter()).find(|m| m.absorbed.contains(&e));
    let e = into.map_or(e, |m| m.survivor);
    let mut out = crate::insert::pieces_of(e, changes);
    if out.is_empty() {
        out.push(e);
    }
    out.retain(|&e| body.edge(e).is_some());
    out
}

/// Whether another part of the body still runs along one of `edges`, what one side of a touch has
/// left where the blend took another side's edge whole: a round as large as the touch is long
/// comes level with it at its end, and the parts stay within the resolution of one another over a
/// stretch neither has an edge for. Read about ten resolutions along from each end, on the faces at the
/// vertices that stand there apart from the edge's own: a flat face leaves the line faster.
fn grazes(body: &Brep, edges: &[EdgeId], cx: &mut Cx<'_>) -> Result<bool, InsertError> {
    let zone = body.resolution().zone();
    let mut budget = cx.budget();
    let mut found = false;
    'all: for e in edges.iter().filter_map(|&e| body.edge(e)) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let along = |i: u32| curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
        let long: f64 = (0..8).map(|i| along(i).distance(along(i + 1))).sum();
        let own: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        for (v, from, to) in [
            (e.start(), interval.min(), interval.max()),
            (e.end(), interval.max(), interval.min()),
        ] {
            let step = 10.0 * zone.mm() * interval.length() / long;
            if !(step < 0.5 * interval.length()) {
                continue;
            }
            let at = curve.point(from + step.copysign(to - from));
            let beside: BTreeSet<FaceId> = (body.vertices())
                .filter(|w| w.id() != v.id() && w.point().distance(v.point()) <= zone.mm())
                .flat_map(|w| w.edges().flat_map(|x| x.fins().map(|f| f.face)))
                .filter(|f| !own.contains(f))
                .collect();
            for f in beside {
                match scx_bodyq::point_on_face(body, f, at, zone, &mut budget, cx.stop) {
                    Ok(None) => {}
                    Ok(Some(_)) => {
                        found = true;
                        break 'all;
                    }
                    Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
                        return Err(Exhausted { limit }.into());
                    }
                    Err(scx_bodyq::BodyqError::Cancelled) => return Err(InsertError::Stopped),
                    // not read: not taken for a body that is right
                    Err(_) => {
                        found = true;
                        break 'all;
                    }
                }
            }
        }
    }
    // perf: only at a touch one side of which the blend took whole
    cx.scratch.note_charged(budget.used());
    Ok(found)
}

/// `blended`, the blend of `split`'s body, with the edges of each touch joined, and then its
/// vertices still at one of the points split into the first of them there (module docs), its
/// changes composed after `split`'s.
///
/// # Errors
///
/// [`InsertError::Fans`] where a join is refused.
pub(crate) fn join(
    (before, points, touches): (Changes, Vec<Point3>, Vec<Touch>),
    blended: Blended,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = blended;
    let corners = crate::made_corner::traced(corners, &before);
    let mut body = done.body;
    let mut left: Vec<(VertexId, Vec<EdgeId>)> = Vec::with_capacity(touches.len());
    for t in &touches {
        let sides: Vec<Vec<EdgeId>> = (t.edges.iter())
            .map(|&e| now(e, &done.changes, &body))
            .collect();
        let spent = sides.iter().any(Vec::is_empty);
        let edges = sides.concat();
        if spent && grazes(&body, &edges, cx)? {
            return Err(InsertError::Fans {
                vertex: t.vertex,
                cause: scx_local::FanRefusal::Grazes.into(),
            });
        }
        left.push((t.vertex, edges));
    }
    let mut changes = before.then(done.changes, &body, |o| o);
    // no touch has an edge of another's, so joining one leaves the others' edges as they are
    for (vertex, edges) in left {
        let joined = scx_local::join_touching_edges(&body, &edges, cx)
            .map_err(|cause| InsertError::Fans { vertex, cause })?;
        if let Some(joined) = joined {
            changes = changes.then(joined.changes, &joined.body, |o| o);
            body = joined.body;
        }
    }
    let zone = body.resolution().zone().mm();
    let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
    for at in points {
        let near: Vec<VertexId> = body
            .vertices()
            .filter(|v| v.point().distance(at) <= reach(v.accuracy()))
            .map(scx_brep::Vertex::id)
            .collect();
        let Some((&survivor, rest)) = near.split_first() else {
            continue;
        };
        for &other in rest {
            let joined =
                scx_local::join_vertex_fans(&body, survivor, other, cx).map_err(|cause| {
                    InsertError::Fans {
                        vertex: other,
                        cause,
                    }
                })?;
            changes = changes.then(joined.changes, &joined.body, |o| o);
            body = joined.body;
        }
    }
    let report = crate::insert::reported(&body, done.report.work);
    Ok(Blended::new(
        scx_brep::op::Done::new(body, changes, report),
        made,
        corners,
    ))
}
