// Written for solidcorex. Apache-2.0.
//! The edge that splits a blend's support, one surface, into two faces, merged out on a copy
//! where the blend's contact lies past it (row `PF899`, pin #15934).
//!
//! A cylinder joined to a plate is often two faces with a straight split between them, and the
//! face beside the rounded edge can be narrower than the ball reaches: the contact lies on the
//! same cylinder past the split ([`crate::Overflow::Off`]). The pin decides this in closed form
//! and rolls the ball on the face beyond (`cylinder_rollover_supports`, #15767). Where the face
//! beyond is on the same surface, the merged face is the support the ball rolls on, and the
//! blend on it is the pin's.
//!
//! The face beside the edge must be a strip: one loop of the edge, the split, and an edge at
//! each end ([`Strip`]). On the copy each of those end edges is joined to the one that carries
//! it on past the split. After the blend the split must be **proved** to lie in what the blend
//! took, since it is not put back ([`passed`]):
//!
//! - the rail on the merged face is one line, and the split's line is farther from it than the
//!   body's zone all along, so the two do not cross;
//! - at each end, what is left of the joined edge starts at the rail and lies in the part that
//!   was past the split.
//!
//! So at both ends, and then all along, the rail runs between the split and what is left. A
//! contact within the zone of the split, or short of it, is refused as before. Nothing is left of
//! the strip, the split or the strip's end edges, as in the pin's result.
//!
//! This is still a blend again after a refusal (row `PF996` decides it up front). A free end
//! where a support's split ends (row `PF937`) is no longer merged here: the round rolls on over
//! the split to the end (row `PF953`, [`crate::trace::roll_on`]).
//!
//! # Lineage
//!
//! The split is removed. The strip and the face beyond are told as merged, and so is each end
//! edge with the one it was joined to: the lower id holds what is left, which lies in the face
//! beyond ([`crate::own_splits`] tells its merges the same way).

use scx_boolean::Cut;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, Draft, Edge, EdgeId, EdgeShape, FaceId, Fin, VertexId};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use crate::corner::BlendOptions;
use crate::flat::line_of;
use crate::insert::{blend_placed, reported};
use crate::plan::BlendAsk;
use crate::{Blended, InsertError, MadeFace, Overflow, Size};

/// An edge that splits one surface into two faces, and the faces merged across it.
pub(crate) struct Merged {
    body: Brep,
    changes: Changes,
    asks: Vec<BlendAsk>,
    /// The face that holds both.
    face: FaceId,
    /// The split's curve over its interval.
    cut: Cut,
    /// How the blend must have passed the split.
    past: Past,
}

/// The face between a blend's edge and a split beside it: one loop of those two and an edge at
/// each end.
struct Strip {
    /// The blend's edge.
    link: EdgeId,
    /// At each of the split's ends, the vertex and the strip's own edge there.
    ends: [(VertexId, EdgeId); 2],
}

/// A strip that went into the face beyond it.
struct Past {
    /// The blend's edge.
    link: EdgeId,
    /// Each end edge joined to the one that carries it on past the split, and the part of it
    /// that is past.
    ends: [(EdgeId, Extent1d); 2],
}

/// [`Merged`] for `asks` on `body`, refused with `refused`; `None` where the refusal is not a
/// blend's off its face from the start, where no edge there splits it from another face of the
/// same surface, where an edge to merge or join is asked for, or where the merge would take
/// another edge with it.
pub(crate) fn merged(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    refused: &InsertError,
    cx: &Cx<'_>,
) -> Option<Merged> {
    let asked = |e: EdgeId| {
        asks.iter().any(|a| a.edges.contains(&e)) || opts.setbacks.iter().any(|s| s.edge == e)
    };
    let InsertError::Unrolled { overflow, .. } = refused else {
        return None;
    };
    let Overflow::Off { edge, face, .. } = **overflow else {
        return None;
    };
    let (split, strip) = beside(body, edge, face)?;
    if asked(split.id()) {
        return None;
    }
    let EdgeShape::Curve { curve, interval } = split.shape() else {
        return None;
    };
    let cut = Cut::over(curve.clone(), *interval);
    let split = split.id();
    let mut draft = body.edit();
    let made = draft
        .merge_faces_across(split, &std::collections::BTreeSet::new(), cx.doc)
        .ok()?;
    if made.removed != [split] {
        return None;
    }
    let past = strip.joined(&mut draft, asked, cx)?;
    let (body, changes) = draft.finish(cx.doc).ok()?;
    let kept = |f: FaceId| {
        if f == made.absorbed { made.survivor } else { f }
    };
    let asks = asks
        .iter()
        .map(|a| BlendAsk {
            edges: a.edges.clone(),
            size: match &a.size {
                Size::Chamfer(c) => Size::Chamfer(c.with_along(kept)),
                size => size.clone(),
            },
            section: a.section,
        })
        .collect();
    Some(Merged {
        body,
        changes,
        asks,
        face: made.survivor,
        cut,
        past,
    })
}

/// The edge beside `link` that splits the surface of `face`, and `face` as the strip between
/// the two; `None` where it is not one.
fn beside(body: &Brep, link: EdgeId, face: FaceId) -> Option<(Edge<'_>, Strip)> {
    let strip = body.face(face)?;
    let uses: Vec<EdgeId> = strip.uses().map(|u| u.record().edge).collect();
    if strip.loops().len() != 1 || uses.len() != 4 || !uses.contains(&link) {
        return None;
    }
    let near = body.edge(link)?.ends();
    let far = uses.iter().copied().find(|&e| {
        e != link
            && body
                .edge(e)
                .is_some_and(|e| !e.ends().iter().any(|v| near.contains(v)))
    })?;
    let ends = body.edge(far)?.ends();
    let split = splits_at(body, ends[0]).find(|e| e.id() == far)?;
    let own = |v: VertexId| {
        uses.iter()
            .copied()
            .find(|&e| e != far && body.edge(e).is_some_and(|e| e.ends().contains(&v)))
            .map(|e| (v, e))
    };
    let ends = [own(ends[0])?, own(ends[1])?];
    Some((split, Strip { link, ends }))
}

impl Strip {
    /// The strip's end edges joined to those that carry them on, in a draft whose split is
    /// gone. `None` where one is asked for or is not carried on by one edge on its own curve.
    fn joined(
        &self,
        draft: &mut Draft,
        asked: impl Fn(EdgeId) -> bool,
        cx: &Cx<'_>,
    ) -> Option<Past> {
        let mut join = |(v, own): (VertexId, EdgeId)| {
            let length = |e: &EdgeShape| match e {
                EdgeShape::Curve { interval, .. } => Some(interval.length()),
                EdgeShape::Collapsed => None,
            };
            let edge = draft.edge(own)?;
            let (width, first) = (length(edge.shape()?)?, edge.ends()[1] == v);
            let made = draft.join_edges_at_anew(v, cx.doc).ok()?;
            if asked(made.absorbed) || asked(made.survivor) {
                return None;
            }
            let EdgeShape::Curve { interval, .. } = draft.edge(made.survivor)?.shape()? else {
                return None;
            };
            let part = if first {
                Extent1d::new(interval.min() + width, interval.max())
            } else {
                Extent1d::new(interval.min(), interval.max() - width)
            };
            Some((made.survivor, part?))
        };
        Some(Past {
            link: self.link,
            ends: [join(self.ends[0])?, join(self.ends[1])?],
        })
    }
}

/// Whether the blend `made` on `body` of the merged copy `on` is proved to have passed the
/// split by more than the zone, all along it (module docs).
fn passed(on: &Merged, past: &Past, body: &Brep, made: &[MadeFace]) -> bool {
    let proved = || -> Option<bool> {
        let mut rails = body.edges().filter(|e| {
            let beside = |f: FaceId| e.fins().any(|x| x.face == f);
            beside(on.face)
                && made
                    .iter()
                    .any(|m| m.edge() == past.link && beside(m.face()))
        });
        let (rail, None) = (rails.next()?, rails.next()) else {
            return None;
        };
        let ends = rail.ends();
        for &(edge, part) in &past.ends {
            let left = body.edge(edge)?;
            let EdgeShape::Curve { interval, .. } = left.shape() else {
                return None;
            };
            let beyond = interval.min() >= part.min() && interval.max() <= part.max();
            if !beyond || !left.ends().iter().any(|v| ends.contains(v)) {
                return None;
            }
        }
        // lines as their curves are, or a net within a thousandth of the zone of one
        let zone = body.resolution().zone().mm();
        let fine = 1e-3 * zone;
        let EdgeShape::Curve { curve, interval } = rail.shape() else {
            return None;
        };
        let (from, along) = line_of(curve, *interval, fine)?;
        let (curve, interval) = (on.cut.curve(), on.cut.interval()?);
        line_of(curve, interval, fine)?;
        let off = |p: Point3| {
            let w = p - from;
            w - along * w.dot(along)
        };
        // the offset from the rail's line changes linearly along the split
        let (a, b) = (
            off(curve.point(interval.min())),
            off(curve.point(interval.max())),
        );
        let d = b - a;
        let dd = d.dot(d);
        let t = if dd > 0.0 {
            (-a.dot(d) / dd).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let recorded = rail.accuracy().map_or(0.0, |r| r.acc.length().mm());
        Some((a + d * t).length() > zone + recorded + 2.0 * fine)
    };
    proved().unwrap_or(false)
}

/// The edges that end at `v` between two faces of one surface that run opposite ways along
/// them, in order.
fn splits_at(body: &Brep, v: VertexId) -> impl Iterator<Item = Edge<'_>> {
    body.vertex(v)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
        .filter_map(|e| {
            let fins: Vec<Fin> = e.fins().collect();
            let &[a, b] = fins.as_slice() else {
                return None;
            };
            let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
            (a.face != b.face && a.sense != b.sense && surface(a.face)? == surface(b.face)?)
                .then_some(e)
        })
}

/// The merged body blended as asked; `None` where the blend is not proved past the split.
///
/// # Errors
///
/// The blend's own, a spent budget and a stop.
pub(crate) fn blend_merged(
    on: &Merged,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Blended { done, made, fills } =
        cx.metered(budget, |cx| blend_placed(&on.body, &on.asks, opts, cx))?;
    if done.body.face(on.face).is_none() || done.changes.faces.split_of(on.face).is_some() {
        return Ok(None);
    }
    if !passed(on, &on.past, &done.body, &made) {
        return Ok(None);
    }
    let report = reported(&done.body, budget.used());
    let changes = on.changes.clone().then(done.changes, &done.body, |o| o);
    Ok(Some(Blended {
        done: Done::new(done.body, changes, report),
        made,
        fills,
    }))
}
