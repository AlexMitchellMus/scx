// Written for solidcorex. Apache-2.0.
//! What the fill at a low end leaves on the part, taken out again (row `PF12078`), and the lines it would
//! not leave whole. A loop is paid for before its uses are read, and every pass over a table of the
//! body before it is made, by the table's slots: a pass walks the empty ones too.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Proofs;
use scx_brep::{Brep, Changes, Document, EdgeId, FaceId, Origin, Refusal, VertexId};
use scx_num::budget::Budget;
use scx_num::vector3d::{Point3, Vec3};

use scx_surface::Surface;

use super::super::{Step, edge_middle};
use crate::insert::InsertError;

/// Told of work before it is done: the stop looked at and the balance charged. Answers what is left.
pub(super) type Pay<'a> = &'a mut dyn FnMut(u64) -> Result<u64, InsertError>;

/// Whether the fill at a low end covers no face of `body` on the plane of the `face` below it, through `at`
/// square to `normal`, but that face, by the changes `joined` of the fill joined to it. A line drawn
/// across that plane under the fill would be covered in part, and not come back.
pub(super) fn alone_below(
    body: &Brep,
    (face, at, normal): (FaceId, Point3, Vec3),
    joined: &Changes,
    pay: Pay<'_>,
) -> Result<bool, InsertError> {
    let tol = body.resolution().approx().mm();
    let c = &joined.faces;
    let touched = (c.replaced.iter().map(|(f, _)| *f))
        .chain(c.removed.iter().copied())
        .chain(c.split.iter().map(|s| s.from))
        .chain(c.merged.iter().flat_map(|g| g.absorbed.iter().copied()));
    'faces: for f in touched {
        pay(1)?;
        let Some(other) = body.face(f).filter(|_| f != face) else {
            continue;
        };
        if !matches!(other.surface(), Surface::Plane(_)) {
            continue;
        }
        for l in other.loops() {
            pay(1 + l.uses().len() as u64)?;
            let off = |p: Point3| (p - at).dot(normal).abs() > tol;
            if l.uses().any(|u| off(u.start().point())) {
                continue 'faces;
            }
        }
        return Ok(false);
    }
    Ok(true)
}

/// `out`, the part with the fill at a low end cut away again, with `pieces`, what came back of the face
/// below that end, one face with the rest of it. Only what the fill left is taken out: an edge of a
/// piece on one of the two `sides` of the fill there (a point and the way from it to its other end), and a
/// vertex there that parts one curve, neither of them the part's own by `changes`, all that was done to
/// the part so far. `None` where nothing merges or the draft does not finish.
///
/// # Errors
///
/// A spent balance or a stop, looked at before each merge and each join.
// perf: PF12078: each merge and each join passes over the edge table and may copy the tables, all of it
// paid; a vertex that does not part two edges is not asked
pub(super) fn pieces_joined(
    out: &Brep,
    pieces: &[FaceId],
    sides: [(Point3, Vec3); 2],
    changes: &Changes,
    doc: Document,
    pay: Pay<'_>,
) -> Step<(Brep, Changes)> {
    let near = out.resolution().approx().mm();
    let within = |p: Point3| {
        sides.into_iter().any(|(q, way)| {
            let t = ((p - q).dot(way) / way.dot(way)).clamp(0.0, 1.0);
            p.distance(q + way * t) <= near
        })
    };
    let new_edge = |e: EdgeId| {
        let made = &changes.edges.created;
        (made.binary_search_by(|(x, _)| x.cmp(&e)).ok())
            .and_then(|k| made.get(k))
            .is_some_and(|(_, os)| !os.iter().any(|o| matches!(o, Origin::Edge(_))))
    };
    let new_vertex = |v: VertexId| {
        let made = &changes.vertices.created;
        (made.binary_search_by(|(x, _)| x.cmp(&v)).ok())
            .and_then(|k| made.get(k))
            .is_some_and(|(_, os)| !os.iter().any(|o| matches!(o, Origin::Vertex(_))))
    };
    let (mut edges, mut corners) = (BTreeSet::new(), BTreeSet::new());
    for l in pieces
        .iter()
        .filter_map(|&f| out.face(f))
        .flat_map(scx_brep::Face::loops)
    {
        pay(1 + l.uses().len() as u64)?;
        for e in l.uses().map(scx_brep::Use::edge) {
            let ends = [e.start(), e.end()];
            for v in ends {
                if within(v.point()) && new_vertex(v.id()) {
                    corners.insert(v.id());
                }
            }
            if ends.into_iter().all(|v| within(v.point()))
                && edge_middle(out, e.id()).is_some_and(within)
                && new_edge(e.id())
            {
                edges.insert(e.id());
            }
        }
    }
    if edges.is_empty() {
        return Ok(None);
    }
    // the edges at each corner, and the faces about them and about what goes
    let mut stars: BTreeMap<VertexId, BTreeSet<EdgeId>> = BTreeMap::new();
    let mut about: BTreeSet<FaceId> = pieces.iter().copied().collect();
    for &v in &corners {
        let star = stars.entry(v).or_default();
        for e in out.vertex(v).iter().flat_map(|x| x.edges()) {
            pay(1 + e.fins().len() as u64)?;
            star.insert(e.id());
            about.extend(e.fins().map(|x| x.face));
        }
    }
    for e in edges.iter().filter_map(|&e| out.edge(e)) {
        pay(1 + e.fins().len() as u64)?;
        about.extend(e.fins().map(|x| x.face));
    }
    // what a merge or a join goes over: the tables, and the loops of the faces it writes
    let mut pass = (out.face_slots() + out.edge_slots() + out.vertex_slots()) as u64;
    for l in about
        .iter()
        .filter_map(|&f| out.face(f))
        .flat_map(scx_brep::Face::loops)
    {
        pay(1)?;
        pass += 1 + l.uses().len() as u64;
    }
    let mut draft = out.edit();
    let none = BTreeSet::new();
    let mut gone = BTreeSet::new();
    for e in edges {
        if gone.contains(&e) {
            continue;
        }
        pay(pass)?;
        if let Ok(merge) = draft.merge_faces_across(e, &none, &doc) {
            gone.extend(merge.removed);
        }
    }
    if gone.is_empty() {
        return Ok(None);
    }
    for (v, star) in stars {
        // a vertex the merge took away, or one that joins anything else, stays as it is
        if star.difference(&gone).count() != 2 {
            continue;
        }
        pay(pass)?;
        if draft.join_edges_at(v, &none, &doc).is_ok() {
            continue;
        }
        let mut left = Budget::new(pay(pass)?);
        let kept = &mut BTreeMap::new();
        let joined = draft.join_curves_at_kept(v, &doc, Proofs::Prove, kept, &mut left);
        pay(left.used())?;
        match joined {
            Err(Refusal::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(Refusal::Stopped) => return Err(InsertError::Stopped),
            Ok(_) | Err(_) => {}
        }
    }
    pay(pass)?;
    Ok(draft.finish(&doc).ok())
}

#[cfg(test)]
mod tests;
