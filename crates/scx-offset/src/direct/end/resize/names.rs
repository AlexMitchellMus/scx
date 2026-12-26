// Written for solidcorex. Apache-2.0.
//! Which old piece of the wall, and which old edge of its two rims, each new one is part of.
//! Healing makes one piece of the two beside the flat and the cut parts it again, so the log
//! says that each came from both. A saved pick on one side of the flat would then take both.
//! Here a piece is part of the old one whose arc about the axis it lies on.
//!
//! The flat is cut anew, with new edges. Its chord at an end is the old chord there, and a side
//! is the old side on that hand of the flat's middle.
use super::{Brep, Done, FaceId, Moved, OffsetError, Surface, topology};
use crate::thin::outward_plane;
use scx_brep::op::Report;
use scx_brep::{Changes, Document, EdgeId, EntityChanges, Origin, Origins, Split, Tracked};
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

/// Where an edge of the flat is: at an end of the bar, or on either hand of the flat's middle.
#[derive(Clone, Copy)]
enum Place {
    Chord(usize),
    Side([bool; 2]),
}

impl Place {
    fn meets(self, other: Self) -> bool {
        match (self, other) {
            (Self::Chord(a), Self::Chord(b)) => a == b,
            (Self::Side([a, b]), Self::Side([c, d])) => a && c || b && d,
            _ => false,
        }
    }
}

/// The edges of a flat of the bar about `wall`. A side is on both hands where it goes over the
/// flat's middle by more than `middle`.
fn border(
    b: &Brep,
    flat: FaceId,
    ends: [FaceId; 2],
    wall: &Cylinder,
    axis: Vec3,
    middle: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Vec<(EdgeId, Place)>> {
    let f = b.face(flat)?;
    let across = axis.cross(outward_plane(f)?.1).normalized()?.as_vec();
    let mut out = Vec::new();
    for u in f.uses() {
        tick()?;
        let e = u.edge();
        let end = ends
            .iter()
            .position(|&end| e.fins().any(|fin| fin.face == end));
        let place = if let Some(end) = end {
            Place::Chord(end)
        } else {
            let off = [e.start().point(), e.middle()?, e.end().point()]
                .map(|p| (p - wall.frame().origin()).dot(across));
            let most = off
                .into_iter()
                .fold(0., |a: f64, b| if b.abs() > a.abs() { b } else { a });
            Place::Side([
                most < 0. || off.into_iter().any(|x| x < -middle),
                most > 0. || off.into_iter().any(|x| x > middle),
            ])
        };
        out.push((e.id(), place));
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

/// Adds to `links`, with no old one, every entity that the log says is part of one of `olds` and
/// that is not. Whether the log says just what `links` do.
fn told<I: Tracked>(log: &EntityChanges<I>, olds: &BTreeSet<I>, links: &mut Links<I>) -> bool {
    let mut same = true;
    for old in olds {
        let kept: BTreeSet<I> = log.kept(*old).into_iter().collect();
        let own = links.iter().filter(|(_, from)| from.contains(old));
        same &= own.map(|(new, _)| new).eq(kept.iter());
        for new in kept {
            links.entry(new).or_default();
        }
    }
    same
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

/// `links` with the new ids of `renamed`, written into the log for `olds`.
fn tell<I: Tracked>(
    log: &mut EntityChanges<I>,
    olds: &BTreeSet<I>,
    links: Links<I>,
    renamed: &BTreeMap<I, I>,
) {
    let own: BTreeSet<Origin> = olds.iter().map(|o| o.origin()).collect();
    let links: Links<I> = links
        .into_iter()
        .map(|(new, from)| (renamed.get(&new).copied().unwrap_or(new), from))
        .collect();
    for (new, origins) in &mut log.created {
        if let Some(from) = links.get(new) {
            let other = origins.iter().filter(|o| !own.contains(o)).copied();
            *origins = Origins::new(other.chain(from.iter().map(|o| o.origin())).collect());
        }
    }
    // A split keeps the order the log found for its pieces.
    log.split.retain_mut(|s| {
        if olds.contains(&s.from) {
            s.pieces
                .retain(|p| links.get(p).is_some_and(|from| from.contains(&s.from)));
        }
        s.pieces.len() > 1
    });
    for &from in olds {
        let own = links.iter().filter(|(_, old)| old.contains(&from));
        let pieces: Vec<I> = own.map(|(&new, _)| new).collect();
        if pieces.len() < 2 {
            continue;
        }
        match log.split.binary_search_by_key(&from, |s| s.from) {
            Err(at) => log.split.insert(at, Split { from, pieces }),
            Ok(at) => {
                let said = log.split.get_mut(at).map(|s| &mut s.pieces);
                if let Some(said) = said {
                    said.extend(
                        pieces
                            .into_iter()
                            .filter(|p| !said.contains(p))
                            .collect::<Vec<_>>(),
                    );
                }
            }
        }
    }
}

/// `made`, a resize of `b` with `flat` cut anew, with each piece of the wall and of its rims
/// named after the old pieces it lies on, and the edges of the flat after the old ones.
// perf: where the log said more, the body is finished once more to give those pieces their ids.
pub(super) fn own_pieces(
    b: &Brep,
    flat: FaceId,
    ends: [FaceId; 2],
    walls: [&Cylinder; 2],
    made: Done<Moved>,
    doc: Document,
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
    let (mut faces, mut edges) = (links(&faces, slack), links(&edges, slack));
    let axis = old.frame().z().as_vec();
    let middle = slack * radius;
    let sides = border(b, flat, ends, old, axis, middle, tick)?;
    for f in made.changes.faces.kept(flat) {
        for (new, at) in border(&made.body, f, [*a, *z], new, axis, middle, tick)? {
            let from = sides.iter().filter(|(_, was)| was.meets(at));
            edges.entry(new).or_default().extend(from.map(|(e, _)| *e));
        }
    }
    let walls: BTreeSet<_> = was.iter().map(|r| r.wall).collect();
    let lines = was.iter().map(|r| r.edge);
    let lines: BTreeSet<_> = lines.chain(sides.iter().map(|(e, _)| *e)).collect();
    let same = told(&made.changes.faces, &walls, &mut faces);
    if told(&made.changes.edges, &lines, &mut edges) && same {
        return Some(Ok(made));
    }
    Some(named(made, (&walls, faces), (&lines, edges), doc).ok_or_else(invalid))
}

fn named(
    mut made: Done<Moved>,
    (walls, faces): (&BTreeSet<FaceId>, Links<FaceId>),
    (lines, edges): (&BTreeSet<EdgeId>, Links<EdgeId>),
    doc: Document,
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
        let (body, changes): (Brep, Changes) = draft.finish(&doc).ok()?;
        made = made.then(Done::new(body, changes, Report::empty(0)));
    }
    tell(&mut made.changes.faces, walls, faces, &new_faces);
    tell(&mut made.changes.edges, lines, edges, &new_edges);
    Some(made)
}
