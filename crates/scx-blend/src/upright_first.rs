// Written for solidcorex. Apache-2.0.
//! A picked edge whose chamfer parts two picks beside it (row `PF13019`, Brett D166 and D209).
//!
//! **The case.** Two picked edges of a flat face, `E_1` and `E_2`, meet at a corner whose third edge `U`
//! is picked too, for a chamfer. The chamfer of `U` cuts the corner off: `E_1` and `E_2` no longer meet,
//! each ends where the chamfer's plane crosses it, and between the two ends stands a short edge nobody
//! picked. Two real ends, which the part as given doesn't have.
//!
//! **The rule** (ruled 12-31). Each of them is an end like any other on the part with `U` cut
//! ([`crate::EndStyle`]): under `Square` it stops square where the short edge goes on from its pick within
//! the fillet tangency, and on the chamfer's plane where it turns away more; under `RunOn` it goes
//! straight on where a lone pick has that choice. So where one of the two has such a square end, `U` is
//! cut first and the rest is blended on what that leaves, as two requests would ([`leads`], [`split`]).
//! `U` goes first as well where its chamfer is so wide that the two blends beside it do not reach each other:
//! then no corner is left for one blend to make. Else, both turning away more, they meet on `U`'s chamfer
//! either way, and the request is built as one. The rule before D166 ([`crate::EndStyle::AsBefore`]) is not touched.
//!
//! **What stays.** The short edge between the two ends, or a part of it, may be left sharp. It is no edge of
//! the part as given, so nobody could have picked it: the blend says so once for each corner
//! ([`WarningKind::BlendLeftLand`], [`said`]).
//!
//! **Read** where `U` and the two picks are lines, all their faces planes, the corner of three edges and
//! convex along each of them; any other corner is built as before.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Mm, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::vector3d::Vec3;
use scx_surface::blend::Section;

use crate::insert::{Blended, InsertError, spend, spend_units};
use crate::runout::{leaving, outward};
use crate::{BlendAsk, BlendOptions, Size};

/// A corner of the part where a chamfer parts two picks.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Joint {
    /// The edge chamfered.
    upright: EdgeId,
    /// The two picks it parts, by id.
    picks: [EdgeId; 2],
    /// The face both lie on.
    support: FaceId,
    /// Whether each ends square on the part with the upright cut.
    square: [bool; 2],
    /// Whether the two blends leave a part of the short edge between them, or only just touch on it.
    clear: bool,
    /// How much of each the upright's chamfer takes.
    takes: [f64; 2],
    /// The corner, and how much one pick turns into the other there, in radians.
    corner: VertexId,
    turn: f64,
}

/// The corners of `asks` where a picked chamfer parts two picks (module docs), by the upright's id and then in
/// the order of its ends. None under the rule before D166.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF13019: of each picked chamfer of a line the edges at its two ends, and where both others there are
// picked their faces' planes and one wedge; nothing where no pick is a chamfer
pub(crate) fn joints(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Joint>, InsertError> {
    let chamfer = |a: &BlendAsk| matches!(a.size, Size::Chamfer(_)) && a.section == Section::Chord;
    spend_units(budget, cx.stop, asks.len() as u64)?;
    if !opts.ends.stops() || !asks.iter().any(chamfer) {
        return Ok(Vec::new());
    }
    let mut picked: BTreeMap<EdgeId, &BlendAsk> = BTreeMap::new();
    let mut uprights: BTreeMap<EdgeId, &BlendAsk> = BTreeMap::new();
    for a in asks {
        for &e in &a.edges {
            spend(budget, cx.stop)?;
            picked.insert(e, a);
            if chamfer(a) {
                uprights.insert(e, a);
            }
        }
    }
    // a corner whose shape is asked by name is built as one corner
    let mut named: BTreeSet<VertexId> = BTreeSet::new();
    for c in &opts.corner_at {
        spend(budget, cx.stop)?;
        named.insert(c.vertex);
    }
    for s in &opts.setbacks {
        spend(budget, cx.stop)?;
        named.extend(body.edge(s.edge).into_iter().flat_map(scx_brep::Edge::ends));
    }
    let mut out = Vec::new();
    for (&u, ask) in &uprights {
        let Some(ends) = body.edge(u).map(scx_brep::Edge::ends) else {
            continue;
        };
        for v in ends {
            spend(budget, cx.stop)?;
            if named.contains(&v) {
                continue;
            }
            let mut others = Vec::with_capacity(4);
            for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                spend(budget, cx.stop)?;
                if e.id() != u {
                    others.push(e.id());
                }
                if others.len() > 2 {
                    break;
                }
            }
            others.sort_unstable();
            let [a, b] = others[..] else { continue };
            if a != b
                && let (Some(&of_a), Some(&of_b)) = (picked.get(&a), picked.get(&b))
            {
                let picks = [(a, of_a), (b, of_b)];
                out.extend(joint(body, (u, ask), v, picks, budget, cx)?);
            }
        }
    }
    // where more than one edge of a corner is chamfered, the upright is the one whose two neighbours turn
    // least into each other; at a corner that turns alike (a box's) none is, and each is kept
    let mut least: BTreeMap<VertexId, f64> = BTreeMap::new();
    spend_units(budget, cx.stop, 2 * out.len() as u64)?;
    for j in &out {
        let turn = least.entry(j.corner).or_insert(j.turn);
        *turn = turn.min(j.turn);
    }
    out.retain(|j| least.get(&j.corner).is_none_or(|t| j.turn <= t + ALIKE));
    Ok(out)
}

/// How near two turns at a corner are to be alike, in radians.
const ALIKE: f64 = 1e-9;

/// The two faces of the line `e`, planes; `None` for any other edge.
fn planes_of(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let mut fins = edge.fins().map(|f| f.face);
    let pair = [fins.next()?, fins.next()?];
    (fins.next().is_none()
        && pair[0] != pair[1]
        && pair.iter().all(|&f| outward(body, f).is_some()))
    .then_some(pair)
}

/// The corner `v` of the upright `u` and the picks `picks`, `None` where it isn't of the kind read here.
///
/// The chamfer's plane goes through the two lines parallel to `u`, one on each wall, that stand its setbacks back
/// from `u`; `picks[i]` lies on wall `i`, and ends where it crosses that line. The short edge runs from the one
/// end to the other.
fn joint(
    body: &Brep,
    (u, ask): (EdgeId, &BlendAsk),
    v: VertexId,
    picked: [(EdgeId, &BlendAsk); 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Joint>, InsertError> {
    let size = ask.size.scale().mm();
    let Some(wedge) = crate::carry_on::wedge_on_line(body, u, size, budget, cx)? else {
        return Ok(None);
    };
    let picks = picked.map(|(e, _)| e);
    // how far back on the support each pick's blend reaches
    let mut wide = [None; 2];
    for (wide, (e, of)) in wide.iter_mut().zip(picked) {
        let own = crate::carry_on::wedge_on_line(body, e, of.size.scale().mm(), budget, cx)?;
        *wide = own.and_then(|w| Some((w.faces, crate::round_into_wall::backs_of(&w, &of.size)?)));
    }
    let read = || {
        let backs = crate::round_into_wall::backs_of(&wedge, &ask.size)?;
        let [p, q] = picks;
        let (of_p, of_q) = (planes_of(body, p)?, planes_of(body, q)?);
        let support = of_p.into_iter().find(|f| of_q.contains(f))?;
        let up = leaving(body, u, v)?;
        let (to_p, to_q) = (leaving(body, p, v)?, leaving(body, q, v)?);
        let rounding = scx_num::certified::gamma(64);
        // convex along the upright, and each pick's wall one of its two
        if wedge.concave || up.dot(outward(body, support)?) >= -rounding {
            return None;
        }
        let sides =
            || (wedge.faces.into_iter().zip(wedge.normals)).zip(wedge.into.into_iter().zip(backs));
        // the wall of the pick that leaves by `to`, and how much of it the chamfer takes, the wall convex with
        // the support towards the other pick `other`
        let side = |of: [FaceId; 2], to: Vec3, other: Vec3| {
            let wall = of.into_iter().find(|&f| f != support)?;
            let ((_, normal), (into, back)) = sides().find(|((f, _), _)| *f == wall)?;
            let takes = back / to.dot(into);
            (normal.dot(other) < -rounding && takes.is_finite() && takes > 0.0)
                .then_some((wall, takes))
        };
        let (wall_p, takes_p) = side(of_p, to_p, to_q)?;
        let (wall_q, takes_q) = side(of_q, to_q, to_p)?;
        let short = to_q * takes_q - to_p * takes_p;
        let (length, near) = (short.length(), cx.doc.resolution().approx().mm());
        if wall_p == wall_q || length < near {
            return None;
        }
        let dir = short * (1.0 / length);
        // how far a pick's blend reaches along the short edge, from the pick's own end of it
        let reaches = |wide: Option<([FaceId; 2], [f64; 2])>, to: Vec3| {
            let (faces, backs) = wide?;
            let (_, back) = faces.into_iter().zip(backs).find(|(f, _)| *f == support)?;
            Some(back / to.cross(dir).length())
        };
        let [wide_p, wide_q] = wide;
        let clear = (reaches(wide_p, to_p).zip(reaches(wide_q, to_q)))
            .is_some_and(|(a, b)| a + b <= length + near);
        Some(Joint {
            upright: u,
            picks,
            support,
            square: [
                crate::chain::within_tangency(-to_p, dir),
                crate::chain::within_tangency(-to_q, -dir),
            ],
            clear,
            takes: [takes_p, takes_q],
            corner: v,
            turn: scx_num::fmath::atan2(to_p.cross(to_q).length(), -to_p.dot(to_q)),
        })
    };
    Ok(read())
}

/// The uprights of `joints` that are cut before the rest: those that leave a pick a square end, and those so
/// wide that the two blends beside them do not reach each other: then there is no corner for one blend to make.
/// Not where the corner has no one upright ([`joints`]), nor where an upright is itself a pick beside another, nor where the
/// chamfers would take a pick whole: then nothing of it is left to blend after, and the request is built as one.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn leads(
    body: &Brep,
    joints: &[Joint],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    spend_units(budget, cx.stop, 4 * joints.len() as u64)?;
    // how many edges of each corner may be its upright, and how many of them are that wide
    let mut at: BTreeMap<VertexId, [usize; 2]> = BTreeMap::new();
    for j in joints {
        let [all, clear] = at.entry(j.corner).or_default();
        *all += 1;
        *clear += usize::from(j.clear);
    }
    let goes = |j: &&Joint| {
        let [all, clear] = at.get(&j.corner).copied().unwrap_or_default();
        (j.square.contains(&true) && all == 1) || (j.clear && clear == 1)
    };
    let first: BTreeSet<EdgeId> = (joints.iter()).filter(goes).map(|j| j.upright).collect();
    if first.is_empty() {
        return Ok(first);
    }
    // an upright at one corner may be a pick beside another upright: neither order is the ruled one then
    let mut out = first.clone();
    for j in joints.iter().filter(|j| first.contains(&j.upright)) {
        if j.picks.iter().any(|e| first.contains(e)) {
            out.remove(&j.upright);
        }
    }
    spend_units(budget, cx.stop, 2 * joints.len() as u64)?;
    let mut taken: BTreeMap<EdgeId, f64> = BTreeMap::new();
    for j in joints.iter().filter(|j| out.contains(&j.upright)) {
        for (e, t) in j.picks.into_iter().zip(j.takes) {
            *taken.entry(e).or_insert(0.0) += t;
        }
    }
    let near = cx.doc.resolution().approx().mm();
    let whole = |e: EdgeId| {
        let long = body
            .edge(e)
            .map(|x| (x.end().point() - x.start().point()).length());
        let left = long.zip(taken.get(&e)).map(|(long, t)| long - t);
        left.is_none_or(|left| left < near)
    };
    let gone: Vec<EdgeId> = (joints.iter())
        .filter(|j| out.contains(&j.upright) && j.picks.into_iter().any(whole))
        .map(|j| j.upright)
        .collect();
    for u in gone {
        out.remove(&u);
    }
    Ok(out)
}

/// The picks that go in the first step: the uprights `leads`, and those that meet one of them at its other end, as
/// a single pick does at the top, with all that run on from there corner by corner. Their corner with the
/// upright's chamfer is one corner of one blend, as it is without the two picks at the foot. A run that comes round
/// to a pick beside an upright stays with that one.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF13019: each pick's two ends once, and once more those of the runs followed
pub(crate) fn with_corners(
    body: &Brep,
    asks: &[BlendAsk],
    joints: &[Joint],
    leads: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let ends = |e: EdgeId| body.edge(e).into_iter().flat_map(scx_brep::Edge::ends);
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        spend(budget, cx.stop)?;
        for v in ends(e) {
            at.entry(v).or_default().push(e);
        }
    }
    let mut beside: BTreeSet<EdgeId> = BTreeSet::new();
    for j in joints {
        spend(budget, cx.stop)?;
        if leads.contains(&j.upright) {
            beside.extend(j.picks);
        }
    }
    let mut out = leads.clone();
    let mut seen = leads.clone();
    // the picks of the runs that stay with a foot
    let mut stay: BTreeSet<EdgeId> = beside;
    for &u in leads {
        let mut run: Vec<EdgeId> = vec![u];
        let mut free = true;
        let mut next = 0;
        while let Some(&e) = run.get(next) {
            next += 1;
            for v in ends(e) {
                spend_units(budget, cx.stop, joints.len() as u64)?;
                if e == u && joints.iter().any(|j| j.upright == u && j.corner == v) {
                    continue;
                }
                for &o in at.get(&v).into_iter().flatten() {
                    spend(budget, cx.stop)?;
                    free &= !stay.contains(&o);
                    if !stay.contains(&o) && seen.insert(o) {
                        run.push(o);
                    }
                }
            }
        }
        if free {
            out.extend(run);
        } else {
            stay.extend(run.into_iter().filter(|e| !leads.contains(e)));
        }
    }
    Ok(out)
}

/// `asks` in the part that `first` holds and the rest, each ask with its place in `asks`.
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::type_complexity)]
pub(crate) fn split(
    asks: &[BlendAsk],
    first: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<[Vec<(usize, BlendAsk)>; 2], InsertError> {
    let mut out = [Vec::new(), Vec::new()];
    for (i, a) in asks.iter().enumerate() {
        spend_units(budget, cx.stop, 1 + a.edges.len() as u64)?;
        let (lead, rest): (Vec<EdgeId>, Vec<EdgeId>) =
            a.edges.iter().partition(|e| first.contains(e));
        for (part, edges) in out.iter_mut().zip([lead, rest]) {
            if !edges.is_empty() {
                let (size, section) = (a.size.clone(), a.section);
                part.push((
                    i,
                    BlendAsk {
                        edges,
                        size,
                        section,
                    },
                ));
            }
        }
    }
    Ok(out)
}

/// The warning of each of `joints` whose short edge stays sharp in `made`, or a part of it as long as the
/// resolution: read off the finished body, the edges between the faces the upright's chamfer made and the face
/// both picks lay on.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF13019: the history once, and the edges round each upright's chamfer
pub(crate) fn said(
    joints: &[Joint],
    made: &Blended,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Warning>, InsertError> {
    if joints.is_empty() {
        return Ok(Vec::new());
    }
    let near = cx.doc.resolution().approx().mm();
    let body = &made.done.body;
    let went = (made.done.changes.faces).kept_index(|n| spend_units(budget, cx.stop, n as u64))?;
    let mut chamfers: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    for m in &made.made {
        spend(budget, cx.stop)?;
        chamfers.entry(m.edge).or_default().push(m.face);
    }
    let mut out = Vec::new();
    for j in joints {
        spend(budget, cx.stop)?;
        let support: BTreeSet<FaceId> = went.of(j.support).collect();
        let mut left = 0.0;
        for &f in chamfers.get(&j.upright).into_iter().flatten() {
            for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                spend(budget, cx.stop)?;
                let e = u.edge();
                if e.fins().any(|x| support.contains(&x.face)) {
                    left += (e.end().point() - e.start().point()).length();
                }
            }
        }
        if left >= near {
            out.push(Warning {
                entity: Entity::Edge(j.upright),
                kind: WarningKind::BlendLeftLand {
                    between: j.picks,
                    square: j.square.map(|s| s && opts.ends == crate::EndStyle::Square),
                    length: Mm::new(left),
                },
            });
        }
    }
    Ok(out)
}
