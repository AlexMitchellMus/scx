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
//! two meet on a mitre ([`crate::turn::crossed`]). Asked edges that meet in any other way go in one
//! pass, and where such a run holds both pieces of a step the blend is left as it was.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};

use crate::past_opening::faces_of;
use crate::plan::{BlendAsk, Character, character, convex};
use crate::{PlanError, Size};

/// The asks parted into passes, no two pieces of a step in one; `None` where no two asked edges meet at
/// a step, or a size varies along its edges.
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
) -> Result<Option<Vec<Vec<BlendAsk>>>, PlanError> {
    if asks.iter().any(|a| matches!(a.size, Size::Law(_))) {
        return Ok(None);
    }
    // the asked edges at each vertex, in their order, with the size each is asked
    let mut at: BTreeMap<VertexId, Vec<(EdgeId, f64)>> = BTreeMap::new();
    let mut order: Vec<EdgeId> = Vec::new();
    for a in asks {
        for &e in &a.edges {
            if order.contains(&e) {
                return Ok(None);
            }
            order.push(e);
            for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
                at.entry(v).or_default().push((e, a.size.scale().mm()));
            }
        }
    }
    let mut steps: Vec<[EdgeId; 2]> = Vec::new();
    let mut joined: Vec<[EdgeId; 2]> = Vec::new();
    for (&v, asked) in &at {
        if let [a, b] = asked[..]
            && a.0 != b.0
            && steps_at(body, v, [a, b], tol, budget, stop)?
        {
            steps.push([a.0, b.0]);
            continue;
        }
        joined.extend(asked.windows(2).filter_map(|w| match w {
            [a, b] => Some([a.0, b.0]),
            _ => None,
        }));
    }
    if steps.is_empty() {
        return Ok(None);
    }
    // a concave edge's blend adds material, which an intersection would take off again
    for a in asks {
        for &e in &a.edges {
            if !convex(body, e, a.size.scale().mm(), budget, stop)? {
                return Ok(None);
            }
        }
    }
    // each edge's run, named by one of its edges
    let mut run: BTreeMap<EdgeId, EdgeId> = order.iter().map(|e| (*e, *e)).collect();
    for [a, b] in joined {
        if let (Some(&keep), Some(&gone)) = (run.get(&a), run.get(&b)) {
            for r in run.values_mut().filter(|r| **r == gone) {
                *r = keep;
            }
        }
    }
    // each run in the first pass that holds no run it shares a step with
    let mut pass_of: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for e in &order {
        let Some(&own) = run.get(e) else { continue };
        if pass_of.contains_key(&own) {
            continue;
        }
        let mut taken = BTreeSet::new();
        for pair in &steps {
            let [Some(&a), Some(&b)] = pair.map(|e| run.get(&e)) else {
                continue;
            };
            if a == b {
                return Ok(None);
            }
            let other = if a == own {
                b
            } else if b == own {
                a
            } else {
                continue;
            };
            taken.extend(pass_of.get(&other).copied());
        }
        let first = (0..=taken.len()).find(|k| !taken.contains(k));
        pass_of.insert(own, first.unwrap_or(taken.len()));
    }
    let count = pass_of.values().max().map_or(0, |k| k + 1);
    let in_pass = |e: &EdgeId, k: usize| run.get(e).and_then(|r| pass_of.get(r)) == Some(&k);
    let turns = (0..count).map(|k| {
        let own = asks.iter().map(|a| BlendAsk {
            edges: a.edges.iter().copied().filter(|e| in_pass(e, k)).collect(),
            ..a.clone()
        });
        own.filter(|a| !a.edges.is_empty()).collect()
    });
    Ok(Some(turns.collect()))
}

/// Whether the asked edges `a` and `b`, each with its size, are the two pieces of a line at a step at
/// the vertex `v` ([module docs](self)).
fn steps_at(
    body: &Brep,
    v: VertexId,
    [(a, da), (b, db)]: [(EdgeId, f64); 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(false);
    };
    let others: Vec<EdgeId> = vertex
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| *e != a && *e != b)
        .collect();
    // a face at the vertex that is neither edge's
    let own = [faces_of(body, a), faces_of(body, b)].concat();
    let ledge = (others.iter().flat_map(|e| faces_of(body, *e))).any(|f| !own.contains(&f));
    if others.len() < 2 || !ledge || !in_line(body, v, [a, b], tol) {
        return Ok(false);
    }
    for o in others {
        if character(body, o, da.max(db), budget, stop)? != Character::Smooth {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the edges `a` and `b` lie on one line within `tol`, each on its own side of the vertex `v`.
fn in_line(body: &Brep, v: VertexId, edges: [EdgeId; 2], tol: f64) -> bool {
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return false;
    };
    // the way from the vertex to each edge's other end, where the edge is a line
    let run = |e: EdgeId| -> Option<Vec3> {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        crate::flat::line_of(curve, *interval, tol)?;
        let far = edge.ends().into_iter().find(|x| *x != v)?;
        let far: Point3 = body.vertex(far)?.point();
        Some(far - at)
    };
    let [Some(a), Some(b)] = edges.map(run) else {
        return false;
    };
    // the shorter's end off the longer's line
    let (long, short) = if a.length() >= b.length() {
        (a, b)
    } else {
        (b, a)
    };
    a.dot(b) < 0.0 && long.cross(short).length() <= tol * long.length()
}
