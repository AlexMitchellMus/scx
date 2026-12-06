// Written for solidcorex. Apache-2.0.
//! Chamfers whose Ends meet across an edge not asked, built in two passes (pin #19065,
//! `blend_corner::crossing_ends`).
//!
//! Two chamfered edges `E_i` and `E_j` on a face `A` end at the two vertices `V_i`, `V_j`
//! of an edge `e` of `A` that is not asked (a box's top edges after its upright edges were
//! chamfered: `e` is the short top edge of an upright chamfer `F`). Each End is the
//! ordinary single-edge End on `F`. Where the two bands reach across `e` past each other,
//! the two End ribs cross on `F` and the two rails cross on `A`: the result needs a vertex
//! on `F` where both chamfer planes meet it, which no per-vertex End makes.
//!
//! A chamfer between two planes keeps, near the corner, the half-space on the material's
//! side of its plane, and the part it leaves is the part's intersection with those
//! half-spaces. Intersections commute, so the edges chamfered in two passes, no two edges
//! of one pass meeting this way, build the same solid as the joint chamfer would: each End
//! of the second pass is the single-edge End on the first pass's chamfer.
//!
//! **Where the bands meet.** Along `e`, from `V_i` towards `V_j` (length `L`), the band of
//! `E_i` on `A` reaches `d_i / sin(theta_i)`, `theta_i` the angle between `E_i` and `e` at
//! `V_i` and `d_i` the chamfer's setback. The bands overlap across `e` where
//! `d_i / sin(theta_i) + d_j / sin(theta_j) > L` past the body's resolution; at equality the
//! short edge collapses and the joint construction builds it. The pair is taken only where
//! the overlap is local to the corner: each edge runs away from the other's band (its
//! direction has a positive part along the other band's inward normal in `A`) and each
//! rail has left the other's band by its edge's far end, so parallel, converging or slowly
//! parting edges (a thin wall's two top edges, a tapered top, whose bands overlap along
//! their whole length) stay with the joint construction and the band check's refusal.
//!
//! Only equal chamfers of straight convex edges between two planes are planned. A meeting
//! end is a vertex of three edges, with `A`'s corner convex there; `e` is a line not asked,
//! its other face a plane. Asked edges that share a vertex go in one pass, so every corner
//! the joint construction would build between them is built by it in that pass. The
//! meeting pairs must split the asked edges into two passes (an odd ring of them does not,
//! and is left to the joint construction). Decided from the geometry before anything is
//! built: topology, one tangent per edge end, and each asked edge's convexity.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::plan::{BlendAsk, Character};
use crate::runout::{leaving, outward};
use crate::{Chamfer, PlanError, Size};

/// An asked edge as the plan reads it: a line between two planes, with its setback.
struct Pick {
    edge: EdgeId,
    size: f64,
    ends: [VertexId; 2],
    faces: [FaceId; 2],
}

/// A candidate meeting: picks `i` and `j`, the vertex of each at the edge `e` not asked
/// between them, and the face `A` both lie on along `e`.
struct Candidate {
    picks: [usize; 2],
    at: [VertexId; 2],
    e: EdgeId,
    face: FaceId,
}

fn is_plane(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
}

/// The two distinct faces of `e`, a line; `None` for another curve or a non-manifold edge.
fn line_faces(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let pair: [FaceId; 2] = faces.try_into().ok()?;
    (pair[0] != pair[1]).then_some(pair)
}

fn pick(body: &Brep, edge: EdgeId, size: f64) -> Option<Pick> {
    if !(size.is_finite() && size > 0.0) {
        return None;
    }
    let faces = line_faces(body, edge)?;
    if !faces.iter().all(|&f| is_plane(body, f)) {
        return None;
    }
    let g = body.edge(edge)?;
    let ends = [g.start().id(), g.end().id()];
    (ends[0] != ends[1]).then_some(Pick {
        edge,
        size,
        ends,
        faces,
    })
}

/// The pick's face other than `face`.
fn other_face(pick: &Pick, face: FaceId) -> Option<FaceId> {
    match pick.faces {
        [a, z] if a == face => Some(z),
        [a, z] if z == face => Some(a),
        _ => None,
    }
}

fn degree(body: &Brep, v: VertexId) -> usize {
    body.vertex(v).map_or(0, |x| x.edges().count())
}

/// Every candidate meeting of picks `i` and `j`, from topology alone: an end of each joined
/// by a line `e` not asked, each end a vertex of three edges, `e` on a face both picks lie
/// on, its other face a plane. Every such connector is a candidate, since which of them the
/// bands reach across does not follow from topology and must not depend on orientations.
fn candidates_of(body: &Brep, picks: &[Pick], i: usize, j: usize, found: &mut Vec<Candidate>) {
    let (Some(p), Some(q)) = (picks.get(i), picks.get(j)) else {
        return;
    };
    for vi in p.ends {
        for vj in q.ends {
            if vi == vj || degree(body, vi) != 3 || degree(body, vj) != 3 {
                continue;
            }
            let Some(vertex) = body.vertex(vi) else {
                continue;
            };
            for g in vertex.edges() {
                let e = g.id();
                let joins = (g.start().id() == vi && g.end().id() == vj)
                    || (g.start().id() == vj && g.end().id() == vi);
                if !joins || picks.iter().any(|x| x.edge == e) {
                    continue;
                }
                let Some([f, h]) = line_faces(body, e) else {
                    continue;
                };
                for (face, end_face) in [(f, h), (h, f)] {
                    if other_face(p, face).is_some()
                        && other_face(q, face).is_some()
                        && is_plane(body, end_face)
                    {
                        found.push(Candidate {
                            picks: [i, j],
                            at: [vi, vj],
                            e,
                            face,
                        });
                    }
                }
            }
        }
    }
}

/// The meeting end of a pick at `v` towards the edge `e` on `face`: the pick's unit
/// direction away from `v`, its band's inward unit normal on `face`, and the band's reach
/// along `e` from `v`; `None` where the face's corner at `v` is not convex.
fn meeting_end(
    body: &Brep,
    pick: &Pick,
    v: VertexId,
    e: EdgeId,
    face: FaceId,
    roundoff: f64,
) -> Option<(Vec3, Vec3, f64)> {
    let beside = outward(body, other_face(pick, face)?)?;
    let t = leaving(body, pick.edge, v)?;
    let u = leaving(body, e, v)?;
    // u's part square to the edge, in the face: into the face where its corner is convex,
    // which the material's side of the edge's other face confirms
    let across = u - t * u.dot(t);
    let sine = across.length();
    if !(sine.is_finite() && sine > roundoff) {
        return None;
    }
    let inward = across * (1.0 / sine);
    let side = inward.dot(beside);
    if side.is_nan() || side >= -roundoff {
        return None;
    }
    Some((t, inward, pick.size / sine))
}

/// Whether the candidate's bands reach past each other across its edge, locally: each
/// edge runs away from the other's band, and the reaches along the edge add up to more
/// than its length by more than the body's resolution.
fn meets(body: &Brep, picks: &[Pick], c: &Candidate, roundoff: f64) -> bool {
    let [i, j] = c.picks;
    let [vi, vj] = c.at;
    let (Some(p), Some(q)) = (picks.get(i), picks.get(j)) else {
        return false;
    };
    let (Some((tp, mp, reach_p)), Some((tq, mq, reach_q))) = (
        meeting_end(body, p, vi, c.e, c.face, roundoff),
        meeting_end(body, q, vj, c.e, c.face, roundoff),
    ) else {
        return false;
    };
    if !(tp.dot(mq) > roundoff && tq.dot(mp) > roundoff) {
        return false;
    }
    let (Some(a), Some(b)) = (body.vertex(vi), body.vertex(vj)) else {
        return false;
    };
    let overlap = reach_p + reach_q - (b.point() - a.point()).length();
    if !(overlap.is_finite() && overlap > body.resolution().approx().mm()) {
        return false;
    }
    // local: each rail has left the other's band by its edge's far end (the rails part
    // linearly, so the overlap stays by the corner); a top whose bands overlap along its
    // length (two long edges closer than the setbacks) is the band check's to refuse
    let leaves = |pick: &Pick, at: VertexId, m: Vec3, from: Point3, n: Vec3, width: f64| {
        let far = pick
            .ends
            .iter()
            .find(|&&w| w != at)
            .and_then(|&w| body.vertex(w));
        far.is_some_and(|f| (f.point() + m * pick.size - from).dot(n) >= width)
    };
    leaves(p, vi, mp, b.point(), mq, q.size) && leaves(q, vj, mq, a.point(), mp, p.size)
}

/// `asks` split into the two passes of chamfers whose Ends meet across an edge not asked
/// (the module docs), each pass's asks keeping their sizes and order; `None` where the
/// asks are not all equal chamfers of convex lines between planes, no two meet that way,
/// or the meetings do not split them into two passes.
///
/// # Errors
///
/// A spent budget or a stop while reading a convexity, and a convexity that cannot be
/// read (the pin's `crossing_ends::plan` propagates `is_concave_edge`'s error; PF1218).
pub(crate) fn passes(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Vec<BlendAsk>; 2]>, PlanError> {
    let mut picks: Vec<Pick> = Vec::new();
    for a in asks {
        let Size::Chamfer(Chamfer::Equal(d)) = a.size else {
            return Ok(None);
        };
        for &e in &a.edges {
            if picks.iter().any(|p| p.edge == e) {
                return Ok(None);
            }
            let Some(p) = pick(body, e, d.mm()) else {
                return Ok(None);
            };
            picks.push(p);
        }
    }
    let count = picks.len();
    if count < 2 {
        return Ok(None);
    }
    // picks sharing a vertex go together: each pick's component, named by its first member
    let mut component: Vec<usize> = (0..count).collect();
    for i in 0..count {
        for j in 0..i {
            let (Some(p), Some(q)) = (picks.get(i), picks.get(j)) else {
                continue;
            };
            if !p.ends.iter().any(|v| q.ends.contains(v)) {
                continue;
            }
            let (Some(&ci), Some(&cj)) = (component.get(i), component.get(j)) else {
                continue;
            };
            let (keep, merge) = (ci.min(cj), ci.max(cj));
            for c in &mut component {
                if *c == merge {
                    *c = keep;
                }
            }
        }
    }
    let mut candidates = Vec::new();
    for i in 0..count {
        for j in 0..i {
            candidates_of(body, &picks, i, j, &mut candidates);
        }
    }
    if candidates.is_empty() {
        return Ok(None);
    }
    for p in &picks {
        match crate::plan::character(body, p.edge, p.size, budget, stop) {
            Ok(Character::Sharp(crate::Bend::Convex)) => {}
            Ok(_) => return Ok(None),
            Err(e) => return Err(e),
        }
    }
    let roundoff = gamma(64);
    let mut joins = Vec::new();
    for c in &candidates {
        if !meets(body, &picks, c, roundoff) {
            continue;
        }
        let [i, j] = c.picks;
        let (Some(&ci), Some(&cj)) = (component.get(i), component.get(j)) else {
            return Ok(None);
        };
        if ci == cj {
            return Ok(None);
        }
        joins.push((ci, cj));
    }
    if joins.is_empty() {
        return Ok(None);
    }
    // two-colour the components over the meetings, breadth first from the earliest
    let mut colour: Vec<Option<bool>> = vec![None; count];
    let mut queue = Vec::with_capacity(count);
    for start in 0..count {
        if component.get(start) != Some(&start) || colour.get(start) != Some(&None) {
            continue;
        }
        if let Some(c) = colour.get_mut(start) {
            *c = Some(false);
        }
        queue.clear();
        queue.push(start);
        let mut next = 0;
        while let Some(&at) = queue.get(next) {
            next += 1;
            let Some(Some(here)) = colour.get(at).copied() else {
                continue;
            };
            for &(a, z) in &joins {
                let other = if a == at {
                    z
                } else if z == at {
                    a
                } else {
                    continue;
                };
                match colour.get(other).copied().flatten() {
                    Some(there) if there == here => return Ok(None),
                    Some(_) => {}
                    None => {
                        if let Some(c) = colour.get_mut(other) {
                            *c = Some(!here);
                        }
                        queue.push(other);
                    }
                }
            }
        }
    }
    let mut turns: [Vec<BlendAsk>; 2] = [Vec::new(), Vec::new()];
    let mut i = 0;
    for a in asks {
        let mut edges: [Vec<EdgeId>; 2] = [Vec::new(), Vec::new()];
        for &e in &a.edges {
            let side = component
                .get(i)
                .and_then(|&c| colour.get(c).copied().flatten());
            let Some(second) = side else {
                return Ok(None);
            };
            if let Some(to) = edges.get_mut(usize::from(second)) {
                to.push(e);
            }
            i += 1;
        }
        for (turn, edges) in turns.iter_mut().zip(edges) {
            if !edges.is_empty() {
                turn.push(BlendAsk {
                    edges,
                    size: a.size.clone(),
                    section: a.section,
                });
            }
        }
    }
    if turns.iter().any(Vec::is_empty) {
        return Ok(None);
    }
    Ok(Some(turns))
}
