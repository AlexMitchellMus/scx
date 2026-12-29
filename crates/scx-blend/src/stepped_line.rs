// Written for solidcorex. Apache-2.0.
//! A straight edge that goes up a step, its pieces blended each on its own (row `PF11986`).
//!
//! Two asked edges in one line meet at a vertex where a third face, the ledge, starts: a block with a
//! smaller block on part of its top, the upright edge at the corner they share picked below and above.
//! The two pieces lie between different faces (they may share one), so at the step the two sections
//! differ: the wider stands over or behind the narrower, and what lies between them is ledge, or its
//! underside. Each piece's blend ends on the ledge as it does when that piece is asked alone, and
//! neither reaches past the ledge. A convex edge's blend only takes material off, so what both leave of
//! the part is the joint blend. One after the other would meet the step again: the wider section blended
//! first leaves the narrower overhanging its own ledge. The pin builds the same body by its cliff
//! overflow, the round run on past the vertex and cut there.
//!
//! **Where it applies** is read from the part before any blend ([`passes`]): every asked edge convex,
//! two of them lines in one line, a face at the vertex that is neither's, and a sharp edge there not asked. Without a
//! sharp one the two are one chain on smooth sides; without a face between, their side faces bend and the
//! two meet on a mitre ([`crate::turn::crossed`]).
//!
//! **Which pass an edge goes in** does not depend on the order of the picks. Asked edges that meet in any
//! other way go in one pass, and so do two whose bands are not shown apart on a face they share: they are
//! blended as they are without the step. Bands on a plane along parallel lines are apart where the strips
//! they take of it are ([`strips`]); any other two on one face are not shown so. Where such a run holds
//! both pieces of a step the blend is left as it was. The rest is one rule over the edges' ids.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::{join, root};
use scx_brep::op::{Done, Report, Warning, WarningKind, carried};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, Operand, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::insert::{InsertError, NoItems};
use crate::kept_first::Walk;
use crate::plan::{BlendAsk, Character, character, convex};
use crate::{Chamfer, Size};

/// An asked edge and its ask.
struct Pick<'a> {
    edge: EdgeId,
    ask: &'a BlendAsk,
}

/// The asks parted into passes, no two pieces of a step in one; `None` where no two asked edges meet at
/// a step, a size varies along its edges, or an ask names no edge (the plan's to refuse).
///
/// # Errors
///
/// A convexity that cannot be read, a spent budget or a stop.
pub(crate) fn passes(
    body: &Brep,
    asks: &[BlendAsk],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Vec<BlendAsk>>>, InsertError> {
    let mut walk = Walk::new(budget, stop);
    let mut by_id: BTreeMap<EdgeId, &BlendAsk> = BTreeMap::new();
    for ask in asks {
        walk.step()?;
        if ask.edges.is_empty() || matches!(ask.size, Size::Law(_)) {
            return Ok(None);
        }
        for &e in &ask.edges {
            walk.step()?;
            if by_id.insert(e, ask).is_some() {
                return Ok(None);
            }
        }
    }
    // from here on an edge is its place among the asked ones by id, whatever order they were picked in
    let picks: Vec<Pick<'_>> = by_id
        .into_iter()
        .map(|(edge, ask)| Pick { edge, ask })
        .collect();
    let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (i, p) in picks.iter().enumerate() {
        walk.step()?;
        for v in body.edge(p.edge).into_iter().flat_map(scx_brep::Edge::ends) {
            at.entry(v).or_default().push(i);
        }
    }
    let mut steps: Vec<[usize; 2]> = Vec::new();
    let mut run: Vec<usize> = (0..picks.len()).collect();
    for (&v, here) in &at {
        walk.step()?;
        if let [i, j] = here[..]
            && i != j
            && let (Some(a), Some(b)) = (picks.get(i), picks.get(j))
            && steps_at(body, v, [a, b], tol, &mut walk)?
        {
            steps.push([i, j]);
            continue;
        }
        for w in here.windows(2) {
            walk.step()?;
            if let [i, j] = *w {
                join(&mut run, i, j);
            }
        }
    }
    if steps.is_empty() {
        return Ok(None);
    }
    // a concave edge's blend adds material, which an intersection would take off again
    for p in &picks {
        let (budget, stop) = walk.parts();
        let size = p.ask.size.scale().mm();
        if !convex(body, p.edge, size, budget, stop).map_err(InsertError::Plan)? {
            return Ok(None);
        }
    }
    join_near(body, &picks, &steps, &mut run, tol, &mut walk)?;
    // the runs each run shares a step with
    let mut beside: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for pair in &steps {
        walk.step()?;
        let [a, b] = pair.map(|i| root(&mut run, i));
        if a == b {
            return Ok(None);
        }
        beside.entry(a).or_default().push(b);
        beside.entry(b).or_default().push(a);
    }
    // each run in the first pass that holds no run it shares a step with
    let mut pass_of: BTreeMap<usize, usize> = BTreeMap::new();
    let mut in_pass: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, p) in picks.iter().enumerate() {
        walk.step()?;
        let own = root(&mut run, i);
        let pass = if let Some(&known) = pass_of.get(&own) {
            known
        } else {
            let mut taken = BTreeSet::new();
            for other in beside.get(&own).into_iter().flatten() {
                walk.step()?;
                taken.extend(pass_of.get(other).copied());
            }
            let first = (0..=taken.len()).find(|k| !taken.contains(k));
            let first = first.unwrap_or(taken.len());
            pass_of.insert(own, first);
            first
        };
        in_pass.insert(p.edge, pass);
    }
    let mut turns: Vec<Vec<BlendAsk>> = Vec::new();
    turns.resize_with(pass_of.values().max().map_or(0, |k| k + 1), Vec::new);
    for ask in asks {
        let mut parts: BTreeMap<usize, Vec<EdgeId>> = BTreeMap::new();
        for e in &ask.edges {
            walk.step()?;
            if let Some(&k) = in_pass.get(e) {
                parts.entry(k).or_default().push(*e);
            }
        }
        for (k, edges) in parts {
            if let Some(turn) = turns.get_mut(k) {
                turn.push(BlendAsk {
                    edges,
                    size: ask.size.clone(),
                    section: ask.section,
                });
            }
        }
    }
    Ok(Some(turns))
}

/// Whether the asked edges `a` and `b` are the two pieces of a line at a step at the vertex `v`
/// ([module docs](self)).
fn steps_at(
    body: &Brep,
    v: VertexId,
    [a, b]: [&Pick<'_>; 2],
    tol: f64,
    walk: &mut Walk<'_>,
) -> Result<bool, InsertError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    let mut own = faces(body, a.edge, walk)?;
    own.extend(faces(body, b.edge, walk)?);
    // the other edges there, and whether a face there is neither asked edge's
    let (mut others, mut ledge) = (Vec::new(), false);
    for e in vertex.edges() {
        walk.step()?;
        if e.id() != a.edge && e.id() != b.edge {
            others.push(e.id());
            ledge |= faces(body, e.id(), walk)?.iter().any(|f| !own.contains(f));
        }
    }
    if others.len() < 2 || !ledge || !in_line(body, v, [a.edge, b.edge], tol, walk)? {
        return Ok(false);
    }
    let size = a.ask.size.scale().mm().max(b.ask.size.scale().mm());
    for o in others {
        let (budget, stop) = walk.parts();
        let bend = character(body, o, size, budget, stop).map_err(InsertError::Plan)?;
        if bend != Character::Smooth {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The faces of edge `e`, each use of it paid for.
fn faces(body: &Brep, e: EdgeId, walk: &mut Walk<'_>) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut out = BTreeSet::new();
    for f in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
        walk.step()?;
        out.insert(f.face);
    }
    Ok(out)
}

/// The ends of the edge `e`, start first, where it is a line within `tol`.
fn chord(
    body: &Brep,
    e: EdgeId,
    tol: f64,
    walk: &mut Walk<'_>,
) -> Result<Option<[(VertexId, Point3); 2]>, InsertError> {
    walk.step()?;
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let line = curve.line_within_paid(*interval, tol, || walk.step())?;
    Ok(line.map(|_| [edge.start(), edge.end()].map(|v| (v.id(), v.point()))))
}

/// Whether the edges `a` and `b` lie on one line within `tol`, each on its own side of the vertex `v`.
fn in_line(
    body: &Brep,
    v: VertexId,
    [a, b]: [EdgeId; 2],
    tol: f64,
    walk: &mut Walk<'_>,
) -> Result<bool, InsertError> {
    // the way from the vertex to an edge's other end
    let way = |[p, q]: [(VertexId, Point3); 2]| {
        if p.0 == v { q.1 - p.1 } else { p.1 - q.1 }
    };
    let Some(a) = chord(body, a, tol, walk)?.map(way) else {
        return Ok(false);
    };
    let Some(b) = chord(body, b, tol, walk)?.map(way) else {
        return Ok(false);
    };
    // the shorter's end off the longer's line
    let (long, short) = if a.length() >= b.length() {
        (a, b)
    } else {
        (b, a)
    };
    Ok(a.dot(b) < 0.0 && long.cross(short).length() <= tol * long.length())
}

/// Joins in `run` the picks whose bands are not shown apart on a face they share, but for the pieces of
/// one line that `steps` part.
// perf: PF11986: read at a step only; a face with picks of one line alone is not looked at
fn join_near(
    body: &Brep,
    picks: &[Pick<'_>],
    steps: &[[usize; 2]],
    run: &mut [usize],
    tol: f64,
    walk: &mut Walk<'_>,
) -> Result<(), InsertError> {
    let mut line: Vec<usize> = (0..picks.len()).collect();
    for &[i, j] in steps {
        walk.step()?;
        join(&mut line, i, j);
    }
    let mut on: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (i, p) in picks.iter().enumerate() {
        for f in faces(body, p.edge, walk)? {
            on.entry(f).or_default().push(i);
        }
    }
    let mut outward: Outward = BTreeMap::new();
    for (&face, here) in &on {
        // the picks of each line
        let mut lines: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &i in here {
            walk.step()?;
            lines.entry(root(&mut line, i)).or_default().push(i);
        }
        if lines.len() < 2 {
            continue;
        }
        let Some(mut strips) = strips(body, face, picks, &lines, tol, &mut outward, walk)? else {
            for w in here.windows(2) {
                walk.step()?;
                if let [i, j] = *w {
                    join(run, i, j);
                }
            }
            continue;
        };
        walk.steps(strips.len())?;
        strips.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]).then(a.1.cmp(&b.1)));
        // the farthest any strip so far reaches, and the line it is of
        let mut far: Option<(f64, usize)> = None;
        for ([lo, hi], l) in strips {
            if let Some((reach, last)) = far
                && lo <= reach + tol
            {
                let both = [last, l].map(|k| lines.get(&k).map_or(&[][..], Vec::as_slice));
                let mut one: Option<usize> = None;
                for &i in both.into_iter().flatten() {
                    walk.step()?;
                    join(run, *one.get_or_insert(i), i);
                }
            }
            if far.is_none_or(|(reach, _)| hi > reach) {
                far = Some((hi, l));
            }
        }
    }
    Ok(())
}

/// The outward normals of the faces read, `None` for one that is not proved a plane.
type Outward = BTreeMap<FaceId, Option<Vec3>>;

/// From and to across the face, and the line's key.
type Strip = ([f64; 2], usize);

/// The strip each of `lines` takes of `face`, from and to across the first of them, with the line's key:
/// as wide as its widest pick's setback either side of it. `None` where the face is not proved a plane,
/// the picks are not parallel lines within `tol`, or a setback is not known.
fn strips(
    body: &Brep,
    face: FaceId,
    picks: &[Pick<'_>],
    lines: &BTreeMap<usize, Vec<usize>>,
    tol: f64,
    outward: &mut Outward,
    walk: &mut Walk<'_>,
) -> Result<Option<Vec<Strip>>, InsertError> {
    let Some(normal) = normal_of(body, face, tol, outward, walk)? else {
        return Ok(None);
    };
    let mut across: Option<(Point3, Vec3, Vec3)> = None;
    let mut out = Vec::new();
    for (&l, of) in lines {
        let mut strip = [f64::INFINITY, f64::NEG_INFINITY];
        for p in of.iter().filter_map(|&i| picks.get(i)) {
            let Some([(_, a), (_, b)]) = chord(body, p.edge, tol, walk)? else {
                return Ok(None);
            };
            let way = b - a;
            let (from, along, side) = match across {
                Some(known) => known,
                None if way.length() > 0.0 => {
                    let along = way / way.length();
                    *across.insert((a, along, normal.cross(along)))
                }
                None => return Ok(None),
            };
            if way.cross(along).length() > tol {
                return Ok(None);
            }
            let Some(wide) = setback(body, p, tol, outward, walk)? else {
                return Ok(None);
            };
            for x in [a, b].map(|x| (x - from).dot(side)) {
                strip = [strip[0].min(x - wide), strip[1].max(x + wide)];
            }
        }
        out.push((strip, l));
    }
    Ok(Some(out))
}

/// How far from the edge the blend of `p` ends on either face, where both are proved planes.
fn setback(
    body: &Brep,
    p: &Pick<'_>,
    tol: f64,
    outward: &mut Outward,
    walk: &mut Walk<'_>,
) -> Result<Option<f64>, InsertError> {
    let mut normals = Vec::new();
    for f in faces(body, p.edge, walk)? {
        let Some(n) = normal_of(body, f, tol, outward, walk)? else {
            return Ok(None);
        };
        normals.push(n);
    }
    let [m, n] = normals[..] else {
        return Ok(None);
    };
    // the sine and cosine of the turn from one face to the other, pi less the wedge between them
    let (sin, cos) = (m.cross(n).length(), m.dot(n));
    let size = p.ask.size.scale().mm();
    let wide = match (&p.ask.size, p.ask.section) {
        (Size::Chamfer(Chamfer::Equal(_) | Chamfer::Distances { .. }), Section::Chord) => size,
        // the feet of the ball that touches both faces
        (Size::Radius(_), Section::Chord | Section::Circle | Section::Conic(_)) => {
            size * sin / (1.0 + cos)
        }
        (Size::ChordWidth(_), Section::Chord | Section::Circle | Section::Conic(_)) => {
            size / (2.0 * (0.5 * (1.0 + cos)).max(0.0).sqrt())
        }
        _ => return Ok(None),
    };
    Ok(wide.is_finite().then_some(wide))
}

/// The outward normal of `face` where it is proved a plane, read once.
fn normal_of(
    body: &Brep,
    face: FaceId,
    tol: f64,
    outward: &mut Outward,
    walk: &mut Walk<'_>,
) -> Result<Option<Vec3>, InsertError> {
    walk.step()?;
    if let Some(&known) = outward.get(&face) {
        return Ok(known);
    }
    let (budget, stop) = walk.parts();
    let plane = match Accuracy::new(Length::from_mm(tol)) {
        Some(acc) => crate::flat::proved_plane(body, face, acc, budget, stop)?,
        None => None,
    };
    let normal = plane.and_then(|p| crate::runout::outward_of(body, face, &p));
    outward.insert(face, normal);
    Ok(normal)
}

/// What the report of `pass`, a blend of `asked`'s body, still says of `cut`, the intersection it is
/// operand `from` of (`None`, the first): each warning and raise on what its entity became. One that
/// names an entity of the body asked which the pass used up, a pick, stands as it is; one whose entity
/// the intersection took off goes with it. Sampled warnings are left out: they are read off the
/// result's own records ([`crate::insert::reported`]).
pub(crate) fn still_said<C>(
    asked: &Brep,
    pass: &Done<NoItems>,
    from: Option<Operand>,
    cut: &Done<C>,
) -> Report<NoItems> {
    let became = |entity: Entity, kind: WarningKind| -> Vec<Warning> {
        let one = Warning { entity, kind };
        if holds(asked, entity) && !holds(&pass.body, entity) {
            return vec![one];
        }
        carried(&[one], from, &cut.changes, &cut.body)
    };
    let mut out = Report::empty(0);
    for w in &pass.report.warnings {
        if !matches!(w.kind, WarningKind::Sampled { .. }) {
            out.warnings.extend(became(w.entity, w.kind));
        }
    }
    for r in &pass.report.raised {
        let on = became(r.entity, WarningKind::AccuracyRaised);
        out.raised.extend(on.into_iter().map(|w| {
            let entity = w.entity;
            scx_brep::op::Raise { entity, ..*r }
        }));
    }
    out.closed.clone_from(&pass.report.closed);
    out
}

/// Whether `body` has the entity `x`.
fn holds(body: &Brep, x: Entity) -> bool {
    match x {
        Entity::Face(f) => body.face(f).is_some(),
        Entity::Edge(e) => body.edge(e).is_some(),
        Entity::Vertex(v) => body.vertex(v).is_some(),
        Entity::Region(r) => body.region(r).is_some(),
        Entity::Shell(s) => body.shell(s).is_some(),
    }
}

#[cfg(test)]
mod tests;
