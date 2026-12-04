// Written for solidcorex. Apache-2.0.
//! The edge that splits a blend's support, one surface, into two faces, merged out on a copy:
//! where it ends at the blend's free end (row `PF937`) and where the blend's contact lies past
//! it (row `PF899`, pin #15934).
//!
//! # At a free end
//!
//! A step in a part often leaves one cylinder as two faces, with a smooth edge between them
//! that ends at the step's vertex. A blend along one of the two faces that stops at that
//! vertex has a rail which crosses the split before it reaches the end face, so the trace on
//! the one face finds no crossing there and the end is refused ([`InsertError::EndFaces`] with
//! [`GeomError::Crossing`]). The split is no feature of the shape: the support is the one
//! surface on both sides of it.
//!
//! After that refusal, and only then, the two faces are merged on a copy
//! ([`scx_brep::Draft::merge_faces_across`]), the copy is blended, and the split is put back
//! on what is left of the merged face: the old edge's own curve over its own interval, cut
//! where the rail now crosses it ([`scx_boolean::imprint_curves`]). Nothing else of the body
//! is written, and where any step fails the first refusal stands.
//!
//! The pin makes no cap at such a vertex (`make_nx1_corner_topology`: more than three edges
//! meet there) and cuts the blend with the whole body, so the split is one more edge its cut
//! meets. The shape and the split's place at this end are the same.
//!
//! # Past the split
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
//! # Lineage
//!
//! **Past the split** the split is removed. The strip and the face beyond are told as merged,
//! and so is each end edge with the one it was joined to: the lower id holds what is left, which
//! lies in the face beyond ([`crate::own_splits`] tells its merges the same way).
//!
//! **At a free end** the result is told from the body given, not from the merged copy: each of the
//! two faces is told as itself, the merge is not told, and the edge put back comes from the
//! split ([`told`]).

use scx_boolean::{BooleanError, Cut, imprint_curves};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, Draft, Edge, EdgeId, EdgeShape, FaceId, Fin, Origin, Origins, Touch, VertexId,
};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use crate::corner::BlendOptions;
use crate::flat::line_of;
use crate::insert::{blend_placed, reported};
use crate::plan::BlendAsk;
use crate::{Blended, GeomError, InsertError, MadeFace, Overflow, Size};

/// An edge that splits one surface into two faces, and the faces merged across it.
pub(crate) struct Merged {
    body: Brep,
    changes: Changes,
    asks: Vec<BlendAsk>,
    /// The split, gone from `body`, with its fins.
    split: EdgeId,
    fins: [Fin; 2],
    /// The face that holds both, and the one it took in.
    face: FaceId,
    absorbed: FaceId,
    /// The split's curve over its interval.
    cut: Cut,
    /// How the blend must have passed the split; `None` where the split is put back.
    past: Option<Past>,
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

/// [`Merged`] for `asks` on `body`, refused with `refused`; `None` where the refusal is neither
/// a free end's with no crossing nor a blend's off its face from the start, where no edge there
/// splits a support of the refused edge from another face of the same surface, where an edge to
/// merge or join is asked for, or where the merge would take another edge with it.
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
    let (split, fins, strip) = match refused {
        InsertError::EndFaces { vertex, cause } => {
            let InsertError::Geom {
                cause: GeomError::Crossing { edge, .. },
                ..
            } = **cause
            else {
                return None;
            };
            let supports: Vec<FaceId> = body.edge(edge)?.fins().map(|f| f.face).collect();
            let (split, fins) = splits_at(body, *vertex).find(|(e, fins)| {
                !asked(e.id()) && fins.iter().any(|f| supports.contains(&f.face))
            })?;
            (split, fins, None)
        }
        InsertError::Unrolled { overflow, .. } => {
            let Overflow::Off { edge, face, .. } = **overflow else {
                return None;
            };
            let (split, fins, strip) = beside(body, edge, face)?;
            (split, fins, Some(strip))
        }
        _ => return None,
    };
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
    let past = match strip {
        Some(strip) => Some(strip.joined(&mut draft, asked, cx)?),
        None => None,
    };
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
        split,
        fins,
        face: made.survivor,
        absorbed: made.absorbed,
        cut,
        past,
    })
}

/// The edge beside `link` that splits the surface of `face`, and `face` as the strip between
/// the two; `None` where it is not one.
fn beside(body: &Brep, link: EdgeId, face: FaceId) -> Option<(Edge<'_>, [Fin; 2], Strip)> {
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
    let (split, fins) = splits_at(body, ends[0]).find(|(e, _)| e.id() == far)?;
    let own = |v: VertexId| {
        uses.iter()
            .copied()
            .find(|&e| e != far && body.edge(e).is_some_and(|e| e.ends().contains(&v)))
            .map(|e| (v, e))
    };
    let ends = [own(ends[0])?, own(ends[1])?];
    Some((split, fins, Strip { link, ends }))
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
fn splits_at(body: &Brep, v: VertexId) -> impl Iterator<Item = (Edge<'_>, [Fin; 2])> {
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
                .then_some((e, [a, b]))
        })
}

/// The merged body blended as asked, and its split put back where the blend ends at it;
/// `None` where the split does not cut what is left of its face into two along one edge, and
/// where a blend past the split is not proved past it.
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
    if let Some(past) = &on.past {
        if !passed(on, past, &done.body, &made) {
            return Ok(None);
        }
        let report = reported(&done.body, budget.used());
        let changes = on.changes.clone().then(done.changes, &done.body, |o| o);
        return Ok(Some(Blended {
            done: Done::new(done.body, changes, report),
            made,
            fills,
        }));
    }
    let cuts = core::slice::from_ref(&on.cut);
    let back = match cx.metered(budget, |cx| imprint_curves(&done.body, on.face, cuts, cx)) {
        Ok(back) => back.done,
        Err(BooleanError::Exhausted { limit }) => {
            return Err(InsertError::Exhausted(scx_num::budget::Exhausted { limit }));
        }
        Err(BooleanError::Cancelled) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    let work = budget.used();
    let Some(pieces) = put_back(on, &back.body, &back.changes) else {
        return Ok(None);
    };
    let first = on.changes.clone().then(done.changes, &done.body, |o| o);
    let mut changes = first.then(back.changes, &back.body, |o| o);
    told(&mut changes, on, &pieces);
    let report = reported(&back.body, work);
    Ok(Some(Blended {
        done: Done::new(back.body, changes, report),
        made,
        fills,
    }))
}

/// What the split became: its new edge, and the face cut off the kept one.
struct Back {
    edge: EdgeId,
    face: FaceId,
    /// Whether the piece that kept the merged face's id is on that face's own side of the
    /// split, so that the new face is what is left of the absorbed one.
    sides: bool,
}

/// The new edge and face of the cut `changes` made of the merged face. `None` where it made
/// more than one of either.
fn put_back(on: &Merged, body: &Brep, changes: &Changes) -> Option<Back> {
    let &[(face, _)] = changes.faces.created.as_slice() else {
        return None;
    };
    let mut between = changes.edges.created.iter().filter_map(|(e, _)| {
        let fins: Vec<Fin> = body.edge(*e)?.fins().collect();
        let holds = |f: FaceId| fins.iter().any(|x| x.face == f);
        (holds(face) && holds(on.face)).then_some((*e, fins))
    });
    let (edge, fins) = between.next()?;
    if between.next().is_some() {
        return None;
    }
    // the edge runs as the split did, so a face on the split's one side uses it as before
    let sense = |of: &[Fin], f: FaceId| of.iter().find(|x| x.face == f).map(|x| x.sense);
    let sides = sense(&fins, on.face) == sense(&on.fins, on.face);
    Some(Back { edge, face, sides })
}

/// `changes`, composed over the merge, the blend and the cut, told from the body the merge
/// started from: the edge put back comes from the split, the absorbed face's piece from it
/// alone, and the kept face took nothing in. Where the cut gave the kept id to the absorbed
/// face's side, the faces stay told as merged and split, which is what happened to the ids.
fn told(changes: &mut Changes, on: &Merged, back: &Back) {
    for (e, from) in &mut changes.edges.created {
        if *e == back.edge {
            *from = Origins::new(vec![Origin::Edge(on.split)]);
        }
    }
    if !back.sides {
        return;
    }
    let faces = &mut changes.faces;
    for (f, from) in &mut faces.created {
        if *f == back.face {
            *from = Origins::new(vec![Origin::Face(on.absorbed)]);
        }
    }
    for m in &mut faces.merged {
        m.absorbed.retain(|f| *f != on.absorbed);
    }
    faces
        .merged
        .retain(|m| !m.absorbed.is_empty() || !m.taken.is_empty());
    if let Err(at) = faces.removed.binary_search(&on.absorbed) {
        faces.removed.insert(at, on.absorbed);
    }
    faces
        .split
        .retain(|s| s.from != on.face && s.from != on.absorbed);
    if let Err(at) = faces.replaced.binary_search_by(|(f, _)| f.cmp(&on.face)) {
        faces.replaced.insert(at, (on.face, Touch::Boundary));
    }
}
