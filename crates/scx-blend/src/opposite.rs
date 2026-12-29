// Written for solidcorex. Apache-2.0.
//! Two edges opposite each other at a corner, blended in one request (row `PF11575`).
//!
//! At a vertex of four edges or more, two edges that share no face there have no wall in common:
//! neither blend's rails reach the other's (a wall parted by a smooth edge is one wall), and each ends on the walls beside the other as it
//! does alone. [`crate::turn::crossed`]'s closed form builds the two in one pass where both are
//! equal rounds between planes, and [`crate::corner`]'s chamfer routes where both chamfers are
//! planes. Every other pair (a loft's leaning edge over a box's upright, two radii) is two
//! blends one after the other, the later one running on into the face the earlier one made: the
//! body less what each takes off alone.
//!
//! **Which first.** A round is where a ball rolls between two walls. The other round leaves
//! those walls as they were, so either order gives one body. The one between planes goes
//! first: its face is a cylinder, which the later one's end meets most simply. A chamfer keeps
//! its distance from its edge, and on a curved wall its face is drawn along the edge that is
//! there: cut first at the corner, that edge is another one and so is its chamfer (up to 0.9
//! mm³ too much taken at 25 degrees of twist and a chamfer of 2, against the section areas
//! summed along the edge). Between planes the face is one plane whatever is left of the edge.
//! So the chamfers on curved walls go first, and two of them opposite each other are not
//! turned.
//!
//! The pin's `touching_at_corners` (#42478) turns constant rounds only, after every other route
//! refused. Here the choice is read from the corner before anything is built.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_surface::blend::Section;

use crate::corner::{CornerRoute, ball_round, classify_within, equal_sizes, plane_round};
use crate::flat::Halt;
use crate::plan::{BlendAsk, Character, Corner, CornerKind, Plan};
use crate::{BlendOptions, Chamfer, InsertError, PlanError, Size, TurnChoice};

/// How opposite edges are built one after the other.
pub(crate) struct Turns {
    /// The asks of each turn, in the order they are built.
    pub(crate) turns: Vec<Vec<BlendAsk>>,
    /// Whether the turns may be built the other way round too: rounds, whose order does not
    /// change the body.
    pub(crate) either_way: bool,
}

/// The faces at `e`.
fn walls(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edge(e)
        .map_or_default(|x| x.fins().map(|f| f.face).collect())
}

/// Whether `a` and `b` have a face in common.
fn share_a_wall(body: &Brep, a: EdgeId, b: EdgeId) -> bool {
    let of_b = walls(body, b);
    walls(body, a).iter().any(|f| of_b.contains(f))
}

/// Whether the edges `a` and `b` that meet at `v` run along one wall that a smooth edge from `v`
/// parts in two (a flat that runs on into a round): their rails meet across it as on one face.
fn share_a_parted_wall(
    body: &Brep,
    [a, b]: [EdgeId; 2],
    v: VertexId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let parts: Vec<EdgeId> = body.vertex(v).map_or_default(|x| {
        x.edges()
            .map(scx_brep::Edge::id)
            .filter(|&o| crate::plan::split_support(body, o, &[a, b]))
            .collect()
    });
    for o in parts {
        if crate::plan::character(body, o, size, budget, stop)? == Character::Smooth {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the corner's own closed form takes the two blends at once. Two rounds between
/// planes of different radii are routed to the mitre, but their axes pass apart and it has no
/// section for them where they share no wall.
fn at_once(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    route: &CornerRoute,
) -> bool {
    let two_radii = corner.blended().iter().all(|&e| plane_round(body, e))
        && corner.blended().iter().all(|&e| ball_round(plan, asks, e))
        && !equal_sizes(plan, asks, corner.blended());
    matches!(route, CornerRoute::Built(_)) && !two_radii
}

/// The turns of `asks` where two of its edges are opposite each other at a corner that is not
/// built at once (the module docs). `None` where there is no such corner, where the asks are
/// not all constant rounds or all equal chamfers, where a setback, a corner style or a swept
/// turn is asked, or where the two are joined by a face that asked edges between them share:
/// their blends meet there and are built together.
///
/// # Errors
///
/// A spent budget or a stop while the plan or the corner is read.
// perf: PF11575: topology only on a request without two edges that meet and share no face; where
// it has them, whether a smooth edge parts a wall of both, and where none does one plan of the request more and the corner's route
pub(crate) fn turns(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Turns>, InsertError> {
    let round = |a: &BlendAsk| matches!(a.size, Size::Radius(_)) && a.section == Section::Circle;
    let chamfer = |a: &BlendAsk| {
        matches!(a.size, Size::Chamfer(Chamfer::Equal(_))) && a.section == Section::Chord
    };
    let chamfers = asks.iter().all(chamfer);
    if !opts.setbacks.is_empty() || opts.any_swept() || !(chamfers || asks.iter().all(round)) {
        return Ok(None);
    }
    let mut edges: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    edges.sort_unstable();
    edges.dedup();
    let ends: Vec<_> = edges
        .iter()
        .map(|&e| body.edge(e).map(scx_brep::Edge::ends))
        .collect();
    let size = asks.iter().map(|a| a.size.scale().mm()).fold(0.0, f64::max);
    let mut budget = cx.budget();
    // the edges that share a wall at a common end are built together
    let mut group: Vec<usize> = (0..edges.len()).collect();
    let mut apart = Vec::new();
    for (i, (&a, ea)) in edges.iter().zip(&ends).enumerate() {
        for (j, (&b, eb)) in edges.iter().zip(&ends).enumerate().skip(i + 1) {
            let (Some(ea), Some(eb)) = (ea, eb) else {
                continue;
            };
            let Some(&v) = ea.iter().find(|v| eb.contains(v)) else {
                continue;
            };
            let shared = share_a_wall(body, a, b)
                || match share_a_parted_wall(body, [a, b], v, size, &mut budget, cx.stop) {
                    Ok(shared) => shared,
                    Err(PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                    Err(PlanError::Stopped) => return Err(InsertError::Stopped),
                    // an edge that does not read is the blend's to refuse
                    Err(_) => {
                        cx.scratch.note_charged(budget.used());
                        return Ok(None);
                    }
                };
            if !shared {
                apart.push(([i, j], v));
                continue;
            }
            if let (Some(&keep), Some(&gone)) = (group.get(i), group.get(j)) {
                for g in &mut group {
                    if *g == gone {
                        *g = keep;
                    }
                }
            }
        }
    }
    let of = |i: usize| group.get(i).copied().unwrap_or(i);
    if apart.is_empty() || apart.iter().any(|&([i, j], _)| of(i) == of(j)) {
        cx.scratch.note_charged(budget.used());
        return Ok(None);
    }
    let plan = crate::plan::plan_as(
        body,
        asks,
        cx.doc.resolution().approx(),
        &mut budget,
        cx.stop,
        opts.reads(cx.settings.proofs),
        cx.promotes(),
    );
    let read = plan.map(|plan| {
        for &(_, v) in &apart {
            let Some(corner) = plan.corner(v) else {
                return Ok(false);
            };
            // a round running on into the other is a join, and three edges meet: not this rule's
            if corner.kind() != CornerKind::Turn
                || opts.corner_style(v) != crate::CornerChoice::Auto
                || opts.turn_at(corner.blended(), v) == TurnChoice::Swept
            {
                return Ok(false);
            }
            let route = classify_within(body, &plan, asks, corner, opts, &mut budget, cx.stop)?;
            if !at_once(body, &plan, asks, corner, &route) {
                return Ok(true);
            }
        }
        Ok(false)
    });
    cx.scratch.note_charged(budget.used());
    match read {
        Ok(Ok(true)) => {}
        Ok(Err(Halt::Exhausted(x))) | Err(PlanError::Exhausted(x)) => {
            return Err(InsertError::Exhausted(x));
        }
        Ok(Err(Halt::Stopped)) | Err(PlanError::Stopped) => return Err(InsertError::Stopped),
        // a plan that does not read is the blend's to refuse
        Ok(Ok(false)) | Err(_) => return Ok(None),
    }
    // whether every edge built with edge `i` lies between planes
    let plane = |i: usize| {
        edges
            .iter()
            .enumerate()
            .filter(|&(j, _)| of(j) == of(i))
            .all(|(_, &e)| plane_round(body, e))
    };
    if chamfers && apart.iter().any(|&([i, j], _)| plane(i) == plane(j)) {
        return Ok(None);
    }
    // each group takes the first turn that none opposite it has, those to go first before the
    // rest and each kind in the body's edge order
    let mut order: Vec<usize> = (0..edges.len()).collect();
    order.sort_by_key(|&i| (plane(i) == chamfers, i));
    let mut turn: Vec<Option<usize>> = vec![None; edges.len()];
    for &i in &order {
        if turn.get(i).copied().flatten().is_some() {
            continue;
        }
        let taken: Vec<usize> = apart
            .iter()
            .filter_map(|&([a, b], _)| match (of(a) == of(i), of(b) == of(i)) {
                (true, _) => Some(b),
                (_, true) => Some(a),
                _ => None,
            })
            .filter_map(|j| turn.get(j).copied().flatten())
            .collect();
        let first = (0..=taken.len()).find(|t| !taken.contains(t));
        for (j, slot) in turn.iter_mut().enumerate() {
            if of(j) == of(i) {
                *slot = first;
            }
        }
    }
    let count = turn.iter().flatten().max().map_or(0, |&t| t + 1);
    let of_turn = |t: usize| -> Vec<BlendAsk> {
        let mine = |e: &EdgeId| {
            edges
                .binary_search(e)
                .is_ok_and(|i| turn.get(i).copied().flatten() == Some(t))
        };
        asks.iter()
            .filter_map(|a| {
                let edges: Vec<EdgeId> = a.edges.iter().copied().filter(mine).collect();
                (!edges.is_empty()).then(|| BlendAsk {
                    edges,
                    size: a.size.clone(),
                    section: a.section,
                })
            })
            .collect()
    };
    Ok(Some(Turns {
        turns: (0..count).map(of_turn).collect(),
        either_way: !chamfers,
    }))
}
