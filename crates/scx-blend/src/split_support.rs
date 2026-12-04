// Written for solidcorex. Apache-2.0.
//! A blend's free end where the edge that splits its support's surface ends too (row `PF937`).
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
//! meets. The shape, the counts and the split's place are the same.
//!
//! **Lineage.** The result is told from the body given, not from the merged copy: each of the
//! two faces is told as itself, the merge is not told, and the edge put back comes from the
//! split ([`told`]).

use scx_boolean::{BooleanError, Cut, imprint_curves};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, FaceId, Fin, Origin, Origins, Touch, VertexId,
};
use scx_num::budget::Budget;

use crate::corner::BlendOptions;
use crate::insert::{blend_placed, reported};
use crate::plan::BlendAsk;
use crate::{Blended, GeomError, InsertError, Size};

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
}

/// [`Merged`] for `asks` on `body`, refused with `refused`; `None` where the refusal is not a
/// free end's with no crossing, or no edge at its vertex splits a support of the refused edge
/// from another face of the same surface, or where the merge would take another edge with it.
pub(crate) fn merged(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    refused: &InsertError,
    cx: &Cx<'_>,
) -> Option<Merged> {
    let InsertError::EndFaces { vertex, cause } = refused else {
        return None;
    };
    let InsertError::Geom {
        cause: GeomError::Crossing { edge, .. },
        ..
    } = **cause
    else {
        return None;
    };
    let supports: Vec<FaceId> = body.edge(edge)?.fins().map(|f| f.face).collect();
    let asked = |e: EdgeId| {
        asks.iter().any(|a| a.edges.contains(&e)) || opts.setbacks.iter().any(|s| s.edge == e)
    };
    let (split, fins) = splits_at(body, *vertex)
        .find(|(e, fins)| !asked(e.id()) && fins.iter().any(|f| supports.contains(&f.face)))?;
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
    })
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

/// The merged body blended as asked and its split put back; `None` where the split does not
/// cut what is left of its face into two along one edge.
///
/// # Errors
///
/// The blend's own, a spent budget and a stop.
pub(crate) fn blend_merged(
    on: Merged,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Blended { done, made, fills } =
        cx.metered(budget, |cx| blend_placed(&on.body, &on.asks, opts, cx))?;
    if done.body.face(on.face).is_none() || done.changes.faces.split_of(on.face).is_some() {
        return Ok(None);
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
    let Some(pieces) = put_back(&on, &back.body, &back.changes) else {
        return Ok(None);
    };
    let first = on.changes.clone().then(done.changes, &done.body, |o| o);
    let mut changes = first.then(back.changes, &back.body, |o| o);
    told(&mut changes, &on, &pieces);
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
