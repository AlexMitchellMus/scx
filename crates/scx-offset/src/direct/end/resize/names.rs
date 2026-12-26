// Written for solidcorex. Apache-2.0.
//! Which old piece of the wall, and which old edge of its two rims, each new one is part of.
//! Healing makes one piece of the two beside the flat and the cut parts it again, so the log
//! says that each came from both. A saved pick on one side of the flat would then take both.
//! Here a piece is part of the old one whose arc about the axis it lies on.
use super::{Brep, Done, FaceId, Moved, OffsetError, Surface, topology};
use scx_brep::op::Report;
use scx_brep::{Changes, Document, EdgeId, EntityChanges, Origin, Origins, Tracked};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Cylinder;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

/// An edge between a piece of the wall and an end of the bar: where its arc starts about the
/// axis, and how far it goes on from there.
struct Rim {
    edge: EdgeId,
    wall: FaceId,
    end: usize,
    from: f64,
    angle: f64,
}

/// The old entities each new one is part of.
type Links<I> = BTreeMap<I, BTreeSet<I>>;

fn rims(
    b: &Brep,
    ends: [FaceId; 2],
    [origin, x, y]: [Vec3; 3],
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<Rim>> {
    let at = |p: Point3| {
        let r = p - Point3::ORIGIN - origin;
        scx_num::fmath::atan2(r.dot(y), r.dot(x))
    };
    let mut out = Vec::new();
    for f in b.faces() {
        if !matches!(f.surface(), Surface::Cylinder(_)) {
            continue;
        }
        for u in f.uses() {
            tick()?;
            let e = u.edge();
            let Some(end) = ends
                .iter()
                .position(|&end| e.fins().any(|fin| fin.face == end))
            else {
                continue;
            };
            let [a, z] = [e.start().point(), e.end().point()].map(at);
            let middle = (at(e.middle()?) - a).rem_euclid(TAU);
            let on = (z - a).rem_euclid(TAU);
            let (from, angle) = if e.start().id() == e.end().id() {
                (a, TAU)
            } else if middle < on {
                (a, on)
            } else {
                (z, TAU - on)
            };
            out.push(Rim {
                edge: e.id(),
                wall: f.id(),
                end,
                from,
                angle,
            });
        }
    }
    Some(out)
}

/// The angle two arcs share, or less than 0 by the gap between them.
fn shared(a: &Rim, b: &Rim) -> f64 {
    let s = (b.from - a.from).rem_euclid(TAU);
    [s - TAU, s, s + TAU]
        .into_iter()
        .map(|s| a.angle.min(s + b.angle) - s.max(0.))
        .fold(f64::NEG_INFINITY, f64::max)
}

/// The pairs that share more than `slack`. One that shares no more with any goes with the
/// nearest, so that nothing loses its name to a gap.
fn links<I: Tracked>(pairs: &[(I, I, f64)], slack: f64) -> Links<I> {
    let mut best: [BTreeMap<I, f64>; 2] = Default::default();
    for &(old, new, s) in pairs {
        for (best, id) in best.iter_mut().zip([old, new]) {
            let most = best.entry(id).or_insert(s);
            *most = most.max(s);
        }
    }
    let [olds, news] = best;
    let nearest = |best: &BTreeMap<I, f64>, id, s: f64| {
        best.get(&id)
            .is_some_and(|&most| most <= slack && s >= most)
    };
    let mut out = Links::new();
    for &(old, new, s) in pairs {
        if s > slack || nearest(&olds, old, s) || nearest(&news, new, s) {
            out.entry(new).or_default().insert(old);
        }
    }
    out
}

/// Whether the log already says no more and no less than `links` of the entities they name.
fn told<I: Tracked>(log: &EntityChanges<I>, links: &Links<I>) -> bool {
    let olds: BTreeSet<I> = links.values().flatten().copied().collect();
    olds.into_iter().all(|old| {
        let kept: BTreeSet<I> = log.kept(old).into_iter().collect();
        links
            .iter()
            .all(|(new, from)| kept.contains(new) == from.contains(&old))
    })
}

/// The new entities that have an old one's id and are not that one alone. An entity that keeps
/// its id is the old one, whatever else the log says, so these need an id of their own.
fn misnamed<I: Tracked>(log: &EntityChanges<I>, links: &Links<I>) -> Vec<I> {
    links
        .iter()
        .filter(|(new, from)| {
            log.origins(**new).is_none()
                && (from.len() != 1
                    || !from.contains(new)
                    || log.merged.iter().any(|m| m.survivor == **new))
        })
        .map(|(&new, _)| new)
        .collect()
}

/// `links` with the new ids of `renamed`, written into the log.
fn tell<I: Tracked>(log: &mut EntityChanges<I>, links: Links<I>, renamed: &BTreeMap<I, I>) {
    let olds: BTreeSet<Origin> = links.values().flatten().map(|o| o.origin()).collect();
    let links: Links<I> = links
        .into_iter()
        .map(|(new, from)| (renamed.get(&new).copied().unwrap_or(new), from))
        .collect();
    for (new, origins) in &mut log.created {
        if let Some(from) = links.get(new) {
            let other = origins.iter().filter(|o| !olds.contains(o)).copied();
            *origins = Origins::new(other.chain(from.iter().map(|o| o.origin())).collect());
        }
    }
    log.split.retain_mut(|s| {
        s.pieces
            .retain(|p| links.get(p).is_none_or(|from| from.contains(&s.from)));
        s.pieces.len() > 1
    });
}

/// `made`, a resize of `b`, with each piece of the wall and of its rims named after the old
/// pieces it lies on.
// perf: where the log said more, the body is finished once more to give those pieces their ids.
pub(super) fn own_pieces(
    b: &Brep,
    ends: [FaceId; 2],
    walls: [&Cylinder; 2],
    made: Done<Moved>,
    doc: &Document,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Result<Done<Moved>, OffsetError>> {
    let invalid = || topology(&ends);
    let [old, new] = walls;
    let x = old.frame().x().as_vec();
    let y = old.frame().z().as_vec().cross(x);
    let about = |c: &Cylinder| [c.frame().origin() - Point3::ORIGIN, x, y];
    let kept = ends.map(|end| made.changes.faces.kept(end));
    let ([a], [z]) = (kept[0].as_slice(), kept[1].as_slice()) else {
        return Some(Err(invalid()));
    };
    let was = rims(b, ends, about(old), tick)?;
    let now = rims(&made.body, [*a, *z], about(new), tick)?;
    // A flat that only touches a rim within the resolution leaves the wall anywhere on a chord
    // of that depth: half its angle, for the old flat and for the new.
    let radius = old.radius().mm().min(new.radius().mm());
    let slack = 2. * scx_num::vector3d::sqrt(2. * b.resolution().zone().mm() / radius);
    let mut edges = Vec::new();
    let mut faces: BTreeMap<(FaceId, FaceId), f64> = BTreeMap::new();
    for old in &was {
        for new in now.iter().filter(|new| new.end == old.end) {
            tick()?;
            let s = shared(old, new);
            edges.push((old.edge, new.edge, s));
            let most = faces.entry((old.wall, new.wall)).or_insert(s);
            *most = most.max(s);
        }
    }
    let faces: Vec<_> = faces.into_iter().map(|((o, n), s)| (o, n, s)).collect();
    let (faces, edges) = (links(&faces, slack), links(&edges, slack));
    if told(&made.changes.faces, &faces) && told(&made.changes.edges, &edges) {
        return Some(Ok(made));
    }
    Some(named(made, faces, edges, doc).ok_or_else(invalid))
}

fn named(
    mut made: Done<Moved>,
    faces: Links<FaceId>,
    edges: Links<EdgeId>,
    doc: &Document,
) -> Option<Done<Moved>> {
    let mut draft = made.body.edit();
    let mut new_edges = BTreeMap::new();
    for e in misnamed(&made.changes.edges, &edges) {
        let (record, sides) = draft.remove_edge(e)?;
        let new = draft.add_edge(record).ok()?;
        draft.derive(new, Origin::Edge(e)).ok()?;
        for f in sides
            .fins
            .iter()
            .map(|fin| fin.face)
            .collect::<BTreeSet<_>>()
        {
            draft.edit_face(f, |face| {
                let uses = face.loops.iter_mut().flat_map(|l| &mut l.uses);
                for u in uses.filter(|u| u.edge == e) {
                    u.edge = new;
                }
            })?;
        }
        new_edges.insert(e, new);
    }
    let mut new_faces = BTreeMap::new();
    for f in misnamed(&made.changes.faces, &faces) {
        let record = draft.remove_face(f)?;
        let new = draft.add_face(record).ok()?;
        draft.derive(new, Origin::Face(f)).ok()?;
        new_faces.insert(f, new);
    }
    if !new_edges.is_empty() || !new_faces.is_empty() {
        let (body, changes): (Brep, Changes) = draft.finish(doc).ok()?;
        made = made.then(Done::new(body, changes, Report::empty(0)));
    }
    tell(&mut made.changes.faces, faces, &new_faces);
    tell(&mut made.changes.edges, edges, &new_edges);
    Some(made)
}
