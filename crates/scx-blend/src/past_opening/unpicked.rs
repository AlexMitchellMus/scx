// Written for solidcorex. Apache-2.0.
//! What the edges nobody picked and the faces lead to where a blend runs past an opening
//! (tangency-labs/scx#3373, tangency-labs/scx#3475).
//!
//! An opening parts every edge and face it is cut through, not only the picked edge. Filling it makes
//! one edge or face of such pieces and cutting it again parts that one anew, so each piece would lead
//! to all of them, however far they lie from the blend, and the vertices between them to every piece.
//! The opening's own wall is gone with the filling, and the cut makes one that comes from nothing.
//!
//! Which edge of the part an edge of the result comes from is told by where it lies: one that lies on
//! one unpicked edge of the part comes from that edge alone, whole or cut short, and a vertex at a
//! vertex of the part from that vertex alone. Where a seam has a whole circle or ellipse start does
//! not count. What lies on a face of the blend, and on no edge of the part or on two, keeps what the
//! steps said of it.
//!
//! A face of the result comes from each face of the part that it lies on: one of the same surface that
//! holds a point inside it, or a point inside which it holds. The blend's own faces come from their
//! edges, and a face that lies on none of the part's keeps what the steps said of it. An edge or a
//! vertex made on a face names the face of the part that one comes from.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::face_contains;
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, EntityChanges, Face, FaceId, Loop, Origin, Origins, Tracked,
    VertexId,
};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::same_surface;

use super::lone_piece::{pay_to_compose, rename, resolved};
use super::{Meter, pay};
use crate::carry_on::{stopped, stops};
use crate::insert::{InsertError, MadeFace, NoItems};

/// What each entity of the result lies on, by its id there: entities of the same kind of the part, in
/// order.
type From<I> = BTreeMap<I, Vec<I>>;

/// Where an edge or a vertex lies.
struct Place<'a> {
    /// Points along it, evenly in its parameter, the first and the last its ends.
    along: [Point3; 5],
    curve: Option<(&'a Curve, &'a Extent1d)>,
}

impl<'a> Place<'a> {
    fn of_edge(body: &'a Brep, e: EdgeId) -> Option<Self> {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let [p, q] = edge.ends();
        let [p, q] = [body.vertex(p)?.point(), body.vertex(q)?.point()];
        let [r, s, t] = [0.25, 0.5, 0.75].map(|t| curve.point(interval.evaluate(t)));
        let along = [p, r, s, t, q];
        let curve = Some((curve, interval));
        Some(Self { along, curve })
    }

    fn of_vertex(body: &'a Brep, v: VertexId) -> Option<Self> {
        let along = [body.vertex(v)?.point(); 5];
        Some(Self { along, curve: None })
    }

    fn middle(&self) -> Point3 {
        let [_, _, middle, _, _] = self.along;
        middle
    }

    /// Between which `x` the middle of what lies on it is.
    fn reach(&self) -> [f64; 2] {
        let about = |c: Point3, r: f64| [c.x - r, c.x + r];
        match self.curve.map(|c| c.0) {
            Some(Curve::Line(_)) => {
                let [p, .., q] = self.along;
                [p.x.min(q.x), p.x.max(q.x)]
            }
            Some(Curve::Circle(c)) => about(c.frame().origin(), c.radius().mm()),
            Some(Curve::Ellipse(c)) => {
                about(c.frame().origin(), c.semi_x().mm().max(c.semi_y().mm()))
            }
            _ => about(self.middle(), 0.0),
        }
    }

    /// Whether `other` lies on it to `near`: on its line, circle or ellipse between its ends, else
    /// at the same points from end to end, whichever way each runs.
    fn holds(&self, other: &Self, near: f64) -> bool {
        if let Some((curve, over)) = self.curve
            && matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_))
        {
            return other.along.iter().all(|p| {
                let foot = curve.invert(*p, Some(over));
                foot.is_ok_and(|foot| curve.foot_within(over, *p, foot).distance <= near)
            });
        }
        let close = |(p, q): (&Point3, &Point3)| p.distance(*q) <= near;
        let (a, b) = (&self.along, &other.along);
        a.iter().zip(b).all(close) || a.iter().zip(b.iter().rev()).all(close)
    }
}

/// Has each edge and vertex of the result that lies on one of `body` come from that one alone, and each
/// face from those it lies on ([module docs](self)). `picked` are the edges blended and `made` its faces
/// in the result. `false` where the part with a new name for an edge or a face does not finish.
///
/// **Cost.** Every entry of the changes and the rims of the `made` faces, once. Each edge and vertex
/// of the part an entry tells of against those of the result within its reach along `x`. The changes
/// composed again for the splits, and all of it twice where an edge's name stayed on another's piece.
/// Each face told of more than one of the part's, or of none, against each the changes tell of: the two
/// surfaces, and on one surface points inside either held against the other's edges.
///
/// The stop is asked for before each entry, edge, vertex and face is read.
///
/// # Errors
///
/// A spent budget, a stop, and edge or face ids that have run out.
pub(super) fn give_back(
    done: &mut Done<NoItems>,
    body: &Brep,
    picked: &[EdgeId],
    made: &[MadeFace],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let before = m.used();
    let given = given_back(done, body, (picked, made), &mut m.budget, cx);
    cx.scratch.note_charged(m.used().saturating_sub(before));
    given
}

/// [`give_back`] on `budget`.
fn given_back(
    done: &mut Done<NoItems>,
    body: &Brep,
    (picked, made): (&[EdgeId], &[MadeFace]),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut edges = edges_from(done, body, picked, made, budget, cx)?;
    let misnamed: Vec<EdgeId> = edges
        .iter()
        .filter(|(now, was)| !was.contains(now) && body.edge(**now).is_some())
        .map(|(now, _)| *now)
        .collect();
    if !misnamed.is_empty() {
        // perf: PF3373: one more edit of the part and its changes composed again, only where the
        // joined edge's name stayed on another's piece
        if !rename(done, &misnamed, budget, cx)? {
            return Ok(false);
        }
        edges = edges_from(done, body, picked, made, budget, cx)?;
    }
    let vertices = vertices_from(done, body, budget, cx)?;
    let Some(faces) = faces_named(done, body, made, budget, cx)? else {
        return Ok(false);
    };
    let (out, changes) = (&done.body, &mut done.changes);
    // a vertex cut into the joined edge names every piece of it: it comes from those it ends
    let told: BTreeSet<EdgeId> = edges.values().flatten().copied().collect();
    let mut ends: BTreeSet<(VertexId, EdgeId)> = BTreeSet::new();
    for (now, was) in &edges {
        pay(1, budget, cx)?;
        let at = out.edge(*now).into_iter().flat_map(scx_brep::Edge::ends);
        ends.extend(at.flat_map(|v| was.iter().map(move |e| (v, *e))));
    }
    for (v, from) in &mut changes.vertices.created {
        pay(count(from.as_slice().len()), budget, cx)?;
        let ends_there = |o: &Origin| match o {
            Origin::Edge(e) => !told.contains(e) || ends.contains(&(*v, *e)),
            _ => true,
        };
        let left: Vec<Origin> = from.iter().copied().filter(ends_there).collect();
        if !left.is_empty() && left.len() < from.as_slice().len() {
            *from = Origins::new(left);
        }
    }
    made_on(out, changes, &faces, budget, cx)?;
    let mut any = come_from(&mut changes.edges, &edges, budget, cx)?;
    any |= come_from(&mut changes.vertices, &vertices, budget, cx)?;
    any |= come_from(&mut changes.faces, &faces, budget, cx)?;
    if any {
        pay_to_compose((out, changes), (&[], &[]), budget, cx)?;
        // an edit of nothing after it: the splits follow from the origins
        *changes = core::mem::take(changes).then(Changes::default(), out, |o| o);
    }
    Ok(true)
}

/// The unpicked edges of `body` that edges of the result off the blend's faces `made` lie on.
fn edges_from(
    done: &Done<NoItems>,
    body: &Brep,
    picked: &[EdgeId],
    made: &[MadeFace],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<From<EdgeId>, InsertError> {
    let out = &done.body;
    let (mut was, mut now) = told_of(&done.changes.edges, budget, cx)?;
    was.retain(|e| !picked.contains(e));
    let loops = made
        .iter()
        .filter_map(|f| out.face(f.face))
        .flat_map(Face::loops);
    for u in loops.flat_map(Loop::uses) {
        pay(1, budget, cx)?;
        now.remove(&u.edge().id());
    }
    let was = places(was, |e| Place::of_edge(body, e), budget, cx)?;
    let now = places(now, |e| Place::of_edge(out, e), budget, cx)?;
    lies_on(body, was, now, budget, cx)
}

/// The vertices of `body` that vertices of the result stand at. A vertex gets no new name: one whose
/// name stands elsewhere keeps the history it has.
fn vertices_from(
    done: &Done<NoItems>,
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<From<VertexId>, InsertError> {
    let (was, now) = told_of(&done.changes.vertices, budget, cx)?;
    let was = places(was, |v| Place::of_vertex(body, v), budget, cx)?;
    let now = places(now, |v| Place::of_vertex(&done.body, v), budget, cx)?;
    let mut from = lies_on(body, was, now, budget, cx)?;
    from.retain(|now, was| was.contains(now) || body.vertex(*now).is_none());
    Ok(from)
}

/// Where each of `ids` lies, `of` it, but for those that lie nowhere.
fn places<'a, I: Tracked>(
    ids: BTreeSet<I>,
    of: impl Fn(I) -> Option<Place<'a>>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(I, Place<'a>)>, InsertError> {
    let mut at = Vec::with_capacity(ids.len());
    for id in ids {
        pay(1, budget, cx)?;
        at.extend(of(id).map(|place| (id, place)));
    }
    Ok(at)
}

/// The entities of the part that `changes` tells of, and those of the result.
fn told_of<I: Tracked>(
    changes: &EntityChanges<I>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(BTreeSet<I>, BTreeSet<I>), InsertError> {
    pay(count(changes.removed.len()), budget, cx)?;
    let mut was: BTreeSet<I> = changes.removed.iter().copied().collect();
    let mut now = BTreeSet::new();
    for (id, origins) in &changes.created {
        pay(1 + count(origins.as_slice().len()), budget, cx)?;
        now.insert(*id);
    }
    for g in &changes.merged {
        pay(1 + count(g.absorbed.len() + g.taken.len()), budget, cx)?;
        was.insert(g.survivor);
        was.extend(&g.absorbed);
        now.insert(g.survivor);
    }
    for s in &changes.split {
        pay(1 + count(s.pieces.len()), budget, cx)?;
        was.insert(s.from);
        now.extend(&s.pieces);
    }
    Ok((was, now))
}

/// Which of `was`, entities of `body`, each of `now` lies on, where it is one.
fn lies_on<I: Tracked>(
    body: &Brep,
    was: Vec<(I, Place<'_>)>,
    mut now: Vec<(I, Place<'_>)>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<From<I>, InsertError> {
    now.sort_by(|a, b| a.1.middle().x.total_cmp(&b.1.middle().x));
    let mut from = From::new();
    for (id, place) in was {
        let mid = place.middle();
        let span = place.along.iter().map(|p| p.distance(mid));
        let near = resolved(body, mid, 2.0 * span.fold(0.0, f64::max), cx);
        let [low, high] = place.reach();
        let start = now.partition_point(|n| n.1.middle().x < low - near);
        let end = now.partition_point(|n| n.1.middle().x <= high + near);
        let within = now.get(start..end).unwrap_or_default();
        pay(1 + count(within.len()), budget, cx)?;
        for (n, _) in within.iter().filter(|n| place.holds(&n.1, near)) {
            from.entry(*n).or_default().push(id);
        }
    }
    from.retain(|_, was| was.len() == 1);
    Ok(from)
}

/// Has each entity of the result in `from` come from what it lies on alone; whether that is another
/// history than it had. The splits are left as they were.
fn come_from<I: Tracked>(
    changes: &mut EntityChanges<I>,
    from: &From<I>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut any = false;
    for (id, origins) in &mut changes.created {
        pay(count(origins.as_slice().len()), budget, cx)?;
        let Some(was) = from.get(id) else { continue };
        let own = Origins::new(was.iter().map(|w| w.origin()).collect());
        if *origins != own {
            *origins = own;
            any = true;
        }
    }
    // what was merged into one it does not lie on was not: its name is gone, and what lies on it, if
    // anything does, names it as an origin
    let mut gone: BTreeSet<I> = changes.removed.iter().copied().collect();
    let mut merged = Vec::with_capacity(changes.merged.len());
    for mut g in core::mem::take(&mut changes.merged) {
        pay(1 + count(g.absorbed.len()), budget, cx)?;
        let Some(was) = from.get(&g.survivor) else {
            merged.push(g);
            continue;
        };
        let (kept, apart): (Vec<I>, Vec<I>) = g.absorbed.iter().partition(|a| was.contains(a));
        let others = was.iter().filter(|w| **w != g.survivor);
        let others = others.filter(|w| !kept.contains(w));
        let taken: Vec<Origin> = others.map(|w| w.origin()).collect();
        any |= !apart.is_empty() || taken != g.taken;
        gone.extend(apart);
        (g.absorbed, g.taken) = (kept, taken);
        if !(g.absorbed.is_empty() && g.taken.is_empty()) {
            merged.push(g);
        }
    }
    changes.merged = merged;
    changes.removed = gone.into_iter().collect();
    Ok(any)
}

/// The faces of `body` that faces of the result lie on which the changes tell of more than one or of none,
/// but for the blend's own, `made`; each that kept the name of one it does not lie on is named anew. `None`
/// where the part does not finish with them.
fn faces_named(
    done: &mut Done<NoItems>,
    body: &Brep,
    made: &[MadeFace],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<From<FaceId>>, InsertError> {
    let changes = &done.changes.faces;
    let (mut was, mut now) = told_of(changes, budget, cx)?;
    // the part's own wall may be left as it was, and what is cut again beside it lies on it too
    pay(count(changes.replaced.len()), budget, cx)?;
    was.extend(changes.replaced.iter().map(|(f, _)| *f));
    now.retain(|f| {
        changes.origins(*f).is_none_or(|from| {
            let faces = from.iter().filter(|o| matches!(o, Origin::Face(_)));
            faces.count() != 1 && !from.iter().any(|o| matches!(o, Origin::Edge(_)))
        })
    });
    for f in made {
        now.remove(&f.face);
    }
    let mut from = faces_under((&done.body, &now), (body, &was), budget, cx)?;
    let misnamed: Vec<FaceId> = from
        .iter()
        .filter(|(now, was)| !was.contains(now) && body.face(**now).is_some())
        .map(|(now, _)| *now)
        .collect();
    if !misnamed.is_empty() {
        // perf: PF3475: one more edit of the part and its changes composed again, only where the
        // joined face's name stayed on another's piece
        let Some(named) = rename_faces(done, &misnamed, budget, cx)? else {
            return Ok(None);
        };
        for (old, new) in named {
            if let Some(was) = from.remove(&old) {
                from.insert(new, was);
            }
        }
    }
    Ok(Some(from))
}

/// Which of `was`, faces of `body`, each of `now` lies on, where it is one. One is left out that may lie on a
/// face which is not read.
fn faces_under(
    (out, now): (&Brep, &BTreeSet<FaceId>),
    (body, was): (&Brep, &BTreeSet<FaceId>),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<From<FaceId>, InsertError> {
    let Some(over) = body.bounding_box() else {
        return Ok(From::new());
    };
    let res = body.resolution();
    let was: Vec<Face<'_>> = was.iter().filter_map(|f| body.face(*f)).collect();
    let mut inside: BTreeMap<FaceId, Vec<Point3>> = BTreeMap::new();
    let mut from = From::new();
    'now: for face in now.iter().filter_map(|f| out.face(*f)) {
        pay(count(was.len()), budget, cx)?;
        let same = |f: &&Face<'_>| same_surface(face.surface(), f.surface(), &over, res);
        let mut old = was.iter().filter(same).peekable();
        if old.peek().is_none() {
            continue;
        }
        let points = points_in(face, budget, cx)?;
        let mut on = Vec::new();
        for f in old {
            let mut held = any_held((body, f.id()), &points, budget, cx)?;
            if held == Some(false) {
                // it may be a small part of the face, which none of the points is on
                let theirs = match inside.entry(f.id()) {
                    Entry::Occupied(e) => e.into_mut(),
                    Entry::Vacant(e) => e.insert(points_in(*f, budget, cx)?),
                };
                held = any_held((out, face.id()), theirs, budget, cx)?;
            }
            match held {
                Some(true) => on.push(f.id()),
                Some(false) => {}
                None => continue 'now,
            }
        }
        if !on.is_empty() {
            from.insert(face.id(), on);
        }
    }
    Ok(from)
}

/// Points inside `face`, over all of it.
fn points_in(face: Face<'_>, budget: &mut Budget, cx: &Cx<'_>) -> Result<Vec<Point3>, InsertError> {
    pay(count(face.uses().count()), budget, cx)?;
    let uvs = face.record().inner_uvs();
    Ok(uvs.into_iter().map(|uv| face.surface().point(uv)).collect())
}

/// Whether the face `f` of `body` holds one of `points`; `None` where one is not read and it holds none.
fn any_held(
    (body, f): (&Brep, FaceId),
    points: &[Point3],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    let mut held = Some(false);
    for p in points {
        match face_contains(body, f, *p, budget, cx.stop) {
            Ok(true) => return Ok(Some(true)),
            Ok(false) => {}
            Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
            Err(_) => held = None,
        }
    }
    Ok(held)
}

/// Gives each of `faces`, which are in order, a new name in the part and in its changes, with the new for
/// the old; `None` where the part does not hold with them.
///
/// # Errors
///
/// A spent budget, a stop, and face ids that have run out.
fn rename_faces(
    done: &mut Done<NoItems>,
    faces: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<(FaceId, FaceId)>>, InsertError> {
    let body = &done.body;
    pay_to_compose((body, &done.changes), (&[], faces), budget, cx)?;
    // the first write copies the tables, and the end reads no more than the part once
    let slots = [
        body.edge_slots(),
        body.face_slots(),
        body.vertex_slots(),
        body.shell_slots(),
        body.region_slots(),
    ];
    pay(slots.map(count).iter().sum(), budget, cx)?;
    for f in body.faces() {
        pay(count(f.uses().count()), budget, cx)?;
    }
    let mut draft = body.edit();
    let mut named = Vec::with_capacity(faces.len());
    for &old in faces {
        // paid for above: the stop alone
        pay(0, budget, cx)?;
        let Some(face) = body.face(old) else { continue };
        let edges: BTreeSet<EdgeId> = face.uses().map(|u| u.edge().id()).collect();
        // their fins in the order they have, which the face's new name keeps its place in
        let fins: Vec<_> = edges
            .into_iter()
            .filter_map(|e| Some((e, draft.adjacency_mut(e)?.fins.clone())))
            .collect();
        let Some(record) = draft.remove_face(old) else {
            continue;
        };
        let new = draft.add_face(record)?;
        for (e, mut fins) in fins {
            for f in fins.iter_mut().filter(|f| f.face == old) {
                f.face = new;
            }
            if let Some(at) = draft.adjacency_mut(e) {
                at.fins = fins;
            }
        }
        draft.derive(new, Origin::Face(old))?;
        named.push((old, new));
    }
    pay(0, budget, cx)?;
    // no face moves, so the shells keep their sides
    let Ok((body, changes)) = draft.finish_sides_carried(cx.doc, &[body]) else {
        return Ok(None);
    };
    done.changes = super::then(Some(core::mem::take(&mut done.changes)), changes, &body);
    done.body = body;
    Ok(Some(named))
}

/// Has each new edge and vertex on a face of `from` name the faces of the part that one lies on in place
/// of those it was only told to come from, which the changes of the faces still do.
fn made_on(
    out: &Brep,
    changes: &mut Changes,
    from: &From<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    // what each face of the result comes from, and by what one was told to come from and does not lie
    // on those that were
    let mut comes = from.clone();
    let mut lost: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    let k = &changes.faces;
    let merged = k.merged.iter().map(|g| (g.survivor, g.absorbed.clone()));
    let told = k.created.iter().map(|(id, os)| {
        let faces = os.iter().filter_map(|o| match o {
            Origin::Face(f) => Some(*f),
            _ => None,
        });
        (*id, faces.collect())
    });
    for (now, told) in merged.chain(told) {
        pay(1 + count(told.len()), budget, cx)?;
        let Some(was) = from.get(&now) else {
            comes.insert(now, told);
            continue;
        };
        for f in told.into_iter().filter(|f| !was.contains(f)) {
            lost.entry(f).or_default().insert(now);
        }
    }
    if lost.is_empty() {
        return Ok(());
    }
    // the faces of the result each edge and vertex is on
    let mut on: BTreeMap<EdgeId, BTreeSet<FaceId>> = BTreeMap::new();
    let mut at: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
    for f in comes.keys().filter_map(|f| out.face(*f)) {
        pay(count(f.uses().count()), budget, cx)?;
        for e in f.uses().map(scx_brep::Use::edge) {
            on.entry(e.id()).or_default().insert(f.id());
            for v in e.ends() {
                at.entry(v).or_default().insert(f.id());
            }
        }
    }
    let own = |beside: Option<&BTreeSet<FaceId>>, origins: &mut Origins| {
        let Some(beside) = beside else { return };
        let mut now = Vec::new();
        for o in origins.iter().copied() {
            let Origin::Face(f) = o else {
                now.push(o);
                continue;
            };
            let from_it = |b: &FaceId| *b == f || comes.get(b).is_some_and(|was| was.contains(&f));
            let not = lost.get(&f).filter(|_| !beside.iter().any(from_it));
            let instead = not.into_iter().flat_map(|not| beside.intersection(not));
            let instead = instead.filter_map(|b| from.get(b)).flatten();
            let before = now.len();
            now.extend(instead.map(|f| Origin::Face(*f)));
            if now.len() == before {
                now.push(o);
            }
        }
        *origins = Origins::new(now);
    };
    for (e, origins) in &mut changes.edges.created {
        pay(count(origins.as_slice().len()), budget, cx)?;
        own(on.get(e), origins);
    }
    for (v, origins) in &mut changes.vertices.created {
        pay(count(origins.as_slice().len()), budget, cx)?;
        own(at.get(v), origins);
    }
    Ok(())
}

fn count(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, TAU};
    use std::sync::Arc;

    use scx_boolean::BooleanOp;
    use scx_brep::op::{NoTrace, Report, Scratch, Settings};
    use scx_brep::{Document, Merge};
    use scx_curve::{Circle, Ellipse, Line};
    use scx_num::budget::Stop;
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::made;

    use super::super::tests::fail_after;
    use super::*;

    fn place<'a>(curve: &'a Curve, over: &'a Extent1d) -> Place<'a> {
        Place {
            along: [0.0, 0.25, 0.5, 0.75, 1.0].map(|t| curve.point(over.evaluate(t))),
            curve: Some((curve, over)),
        }
    }

    /// Whether what of `other` lies over `to` lies on `one` over `from`, its middle within the reach.
    fn on(one: &Curve, from: [f64; 2], other: &Curve, to: [f64; 2]) -> bool {
        let [from, to] = [from, to].map(|[a, b]| Extent1d::new(a, b).unwrap());
        let (one, other) = (place(one, &from), place(other, &to));
        let held = one.holds(&other, 1e-9);
        let [low, high] = one.reach();
        assert!(!held || (low - 1e-9..=high + 1e-9).contains(&other.middle().x));
        held
    }

    #[test]
    fn a_place_holds_what_lies_between_its_ends() {
        let tilted = |turn: f64| {
            let (z, x) = (
                Vec3::new(1.0, 2.0, 2.0) / 3.0,
                Vec3::new(2.0, 1.0, -2.0) / 3.0,
            );
            let (s, c) = (fmath::sin(turn), fmath::cos(turn));
            Frame::new(Point3::new(3.0, -4.0, 5.0), z, x * c + z.cross(x) * s).unwrap()
        };
        let mm = Length::from_mm;
        let line = |a: f64, b: f64| {
            let at = |x: f64| Point3::new(x, 2.0 * x, 1.0);
            Curve::Line(Line::new(at(a), at(b) - at(a)).unwrap())
        };
        let circle =
            |turn| Curve::Circle(Circle::new(tilted(turn), mm(5.0), Sense::Forward).unwrap());
        let ellipse =
            |sense| Curve::Ellipse(Ellipse::new(tilted(0.0), mm(7.0), mm(5.0), sense).unwrap());

        // a line, and one that runs the other way
        assert!(on(&line(0.0, 8.0), [0.0, 1.0], &line(8.0, 0.0), [0.0, 1.0]));
        assert!(on(&line(0.0, 8.0), [0.0, 1.0], &line(8.0, 0.0), [0.0, 0.5]));
        assert!(!on(
            &line(0.0, 8.0),
            [0.0, 0.5],
            &line(8.0, 0.0),
            [0.0, 1.0]
        ));
        // an arc, cut short, past its end, and on the circle read from another start
        let arc = [0.0, FRAC_PI_2];
        assert!(on(&circle(0.0), arc, &circle(0.0), [0.2, 1.0]));
        assert!(!on(&circle(0.0), arc, &circle(0.0), [1.0, 2.0]));
        assert!(!on(&circle(0.0), arc, &circle(0.0), [2.0, 3.0]));
        assert!(on(&circle(0.0), arc, &circle(0.3), [0.0, 1.0]));
        // the whole of one, wherever each starts
        for start in [0.0, 1.0, -2.0] {
            let whole = [start, start + TAU];
            assert!(on(&circle(0.0), [0.0, TAU], &circle(0.3), whole));
            assert!(on(&circle(0.0), whole, &circle(0.3), [0.0, TAU]));
            let (one, other) = (ellipse(Sense::Forward), ellipse(Sense::Reversed));
            assert!(on(&one, [0.0, TAU], &other, whole));
            assert!(!on(&circle(0.0), [0.0, TAU], &one, whole));
        }
        // a spline only from end to end
        let bow = |mut at: Vec<[f64; 3]>, back: bool| {
            if back {
                at.reverse();
            }
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, at, None).unwrap()))
        };
        let at = || vec![[0.0, 0.0, 0.0], [4.0, 6.0, 1.0], [9.0, 0.0, 3.0]];
        for back in [false, true] {
            assert!(on(
                &bow(at(), false),
                [0.0, 1.0],
                &bow(at(), back),
                [0.0, 1.0]
            ));
            assert!(!on(
                &bow(at(), false),
                [0.0, 1.0],
                &bow(at(), back),
                [0.0, 0.9]
            ));
        }
    }

    /// A face of the result that is two of the part's comes from both, also where the points inside it all
    /// lie on the larger one, and its changes stay as they are.
    #[test]
    fn a_face_that_is_two_of_the_parts_comes_from_both() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let block = |[x, y, z]: [f64; 3], size: [f64; 3]| {
            let (up, right) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let at = Frame::new(Point3::new(x, y, z), up, right).unwrap();
            let made = made::block(&at, size.map(Length::from_mm), &doc);
            made.unwrap().body
        };
        // the top in two, the last 2 of its 70 apart
        let whole = block([0.0; 3], [70.0, 25.0, 15.0]);
        let beyond = block([68.0, -5.0, -5.0], [10.0, 35.0, 25.0]);
        let edges = scx_boolean::Imprint::Edges;
        let body = scx_boolean::imprint(&whole, &beyond, edges, &mut cx);
        let body = body.unwrap().body;
        let across = body.edges().find(|e| {
            let ends = e.ends().map(|v| body.vertex(v).unwrap().point());
            ends.iter().all(|p| p.x == 68.0 && p.z == 15.0)
        });
        let across = across.unwrap();
        let mut both: Vec<FaceId> = across.fins().map(|f| f.face).collect();
        both.sort_unstable();
        let mut draft = body.edit();
        draft
            .merge_faces_across(across.id(), &BTreeSet::new(), &doc)
            .unwrap();
        let (out, mut changes) = draft.finish(&doc).unwrap();
        let [merge] = changes.faces.merged.as_slice() else {
            panic!("{:?}", changes.faces.merged);
        };
        let one = merge.survivor;
        let before = changes.faces.clone();
        let mut budget = Budget::new(1 << 20);
        let now = BTreeSet::from([one]);
        let was: BTreeSet<FaceId> = body.faces().map(Face::id).collect();
        let from = faces_under((&out, &now), (&body, &was), &mut budget, &cx).unwrap();
        assert_eq!(from, From::from([(one, both)]));
        assert!(!come_from(&mut changes.faces, &from, &mut budget, &cx).unwrap());
        assert_eq!(changes.faces, before);
    }

    /// Of what a merge took in stays what the one it made lies on, and what it did not name is added.
    #[test]
    fn a_merge_keeps_what_the_one_it_made_lies_on() {
        let f = FaceId::from_raw;
        let merge = |survivor, absorbed: &[u32], taken: &[u32]| Merge {
            survivor: f(survivor),
            absorbed: absorbed.iter().map(|x| f(*x)).collect(),
            taken: taken.iter().map(|x| Origin::Face(f(*x))).collect(),
        };
        let mut changes = EntityChanges::default();
        changes.created = vec![(f(9), Origins::new(vec![Origin::Face(f(1))]))];
        changes.merged = vec![merge(1, &[2, 3], &[]), merge(4, &[5], &[6])];
        changes.removed = vec![f(6), f(7)];
        let on = [(1, vec![1, 2, 7]), (4, vec![4]), (9, vec![3, 5])];
        let on = on.map(|(now, was)| (f(now), was.into_iter().map(f).collect()));
        let from = From::from(on);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::new(1 << 10);
        assert!(come_from(&mut changes, &from, &mut budget, &cx).unwrap());
        assert_eq!(changes.merged, [merge(1, &[2], &[7])]);
        assert_eq!(changes.removed, [3, 5, 6, 7].map(f));
        let both = Origins::new(vec![Origin::Face(f(3)), Origin::Face(f(5))]);
        assert_eq!(changes.created, [(f(9), both)]);
        assert!(!come_from(&mut changes, &from, &mut budget, &cx).unwrap());
    }

    /// A block and two bores through its front face, filled and cut again: each piece of the front face and
    /// of its edges leads to itself, and each bore's wall. The stop is asked for before each entry of the
    /// changes is read, and wherever it is set no more is done; so is the budget's end.
    #[test]
    fn what_an_opening_parts_is_given_back_until_it_is_stopped() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let frame = |at| Frame::new(at, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let size = [70.0, 25.0, 15.0].map(Length::from_mm);
        let whole = made::block(&frame(Point3::ORIGIN), size, &doc);
        let whole = whole.unwrap().body;
        let bores = [20.0, 45.0].map(|x| {
            let [r, h] = [5.0, 80.0].map(Length::from_mm);
            let at = frame(Point3::new(x, 2.0, -25.0));
            made::cylinder(&at, r, h, &doc).unwrap().body
        });
        let mut op =
            |a: &Brep, b: &Brep, how| super::super::op(a, b, how, &mut cx).unwrap().unwrap();
        let body = bores.iter().fold(whole.clone(), |b, bore| {
            op(&b, bore, BooleanOp::Subtract).body
        });
        let (mut out, mut changes) = (body.clone(), None);
        for (how, by) in [(BooleanOp::Union, true), (BooleanOp::Subtract, false)] {
            for bore in &bores {
                let plug = by.then(|| op(&whole, bore, BooleanOp::Intersect).body);
                let step = op(&out, plug.as_ref().unwrap_or(bore), how);
                changes = Some(super::super::then(changes, step.changes, &step.body));
                out = step.body;
            }
        }
        let changes = crate::carry_on::own(changes.unwrap(), &[]);

        // how it goes, what it spends and how often it asks for the stop, set at the time `at`
        let run = |at: usize, limit: u64| {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut budget = Budget::new(limit);
            let mut done = Done::new(out.clone(), changes.clone(), Report::empty(0));
            let fails = fail_after(&stop, ("pay", at));
            let ok = given_back(&mut done, &body, (&[], &[]), &mut budget, &cx);
            (ok, done, budget.used(), fails.left())
        };
        let open = u64::MAX / 2;
        let (ok, done, spent, left) = run(usize::MAX, open);
        assert!(ok.unwrap());
        let asked = usize::MAX - left.unwrap();
        let entries = |k: [usize; 3]| k.iter().sum::<usize>();
        let (f, e, v) = (&changes.faces, &changes.edges, &changes.vertices);
        let told = entries([f.created.len(), e.created.len(), v.created.len()])
            + entries([f.merged.len(), e.merged.len(), v.merged.len()])
            + entries([f.split.len(), e.split.len(), v.split.len()]);
        assert!(told > 20 && asked > told, "{asked} for {told}");

        // three pieces of the front, two walls and the other five faces, each itself alone
        let k = &done.changes;
        assert_eq!(body.faces().count(), 10);
        assert!(k.faces.merged.is_empty() && k.faces.split.is_empty());
        let now: BTreeSet<FaceId> = body.faces().flat_map(|f| k.faces.kept(f.id())).collect();
        let all: BTreeSet<FaceId> = done.body.faces().map(Face::id).collect();
        assert_eq!(now, all);
        assert!(body.faces().all(|f| k.faces.kept(f.id()).len() == 1));
        assert!(body.edges().all(|e| k.edges.kept(e.id()).len() == 1));
        assert!(body.vertices().all(|v| k.vertices.kept(v.id()).len() == 1));

        for at in 0..asked {
            let kind = run(at, open).0.unwrap_err().kind();
            assert_eq!(kind, ErrorKind::Cancelled, "{at} of {asked}");
        }
        assert!(run(asked, open).0.unwrap());
        assert!(run(usize::MAX, spent).0.unwrap());
        for limit in [0, spent / 2, spent - 1] {
            let short = run(usize::MAX, limit).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{limit}");
        }
    }
}
