// Written for solidcorex. Apache-2.0.
//! The crease trim of several chamfers that meet at sharp corners (row `PF11521`): a bore's rim
//! picked together with the top edges of the flats beside it, each chamfer turning into the next,
//! and wide enough that a foot runs over an edge of its face. [`crate::crease`] takes such corners
//! where every edge is a line between planes; here at least one is not (`RollWhy::NotLine`).
//!
//! **The pin's method** is the one trim (`fillet_executive::session::trim_at_creases`): every
//! chain's sheet is traced past its faces and what lies in the material is kept.
//!
//! **Here** each chain's region is made on the body as given and they are taken away one after the
//! other, `B \ W_1 \ W_2 ...`. At a corner where every edge is convex the material lies within each
//! face carried on, so each chamfer runs on past the corner until it is out of the material, and
//! two of them meet where they cross: no mitre is made, and the order does not matter. A line
//! between two planes has one section, so its region is a prism with flat faces; any other chain's
//! is the loft of its sections ([`super::sheet`]).
//!
//! **Where a region stops.** On the plane of the face the chain ends on; where that face is curved,
//! as far past the corner as the wider foot stands from the edge (a line), or as far as its sections
//! were traced (a curve). A region that stops within the material would leave its own end or side
//! standing in the body: such a face refuses the trim, so a stop too short is no wrong body.
//!
//! **Which plans** is told by [`meet`] before anything is built, and a plan it takes is this trim's
//! alone: where the trim then fails, the blend is refused as the crease refused it. A size that
//! varies along its edge is not taken, on a line or a curve: the prism has one section.
//!
//! **Its work** is all on the caller's budget ([`crate::balance`]), the solids made and the
//! Booleans too, and is charged once, whether or not the trim comes to a body.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Entity, Operand};
use scx_curve::Curve;

use super::{
    Chord, Creased, Cut, SHARES, Shares, between_ends, chord_wall, end_face, ends_of, in_order,
    mid, recorded, sheet, started, triangle, triangle_by,
};
use crate::balance::{Share, on_balance};
use crate::crease::{Owned, oriented, own_tools, solids};
use crate::plan::{Character, character};
use crate::{
    Bend, BlendAsk, CornerKind, InsertError, MadeBlend, MadeFace, Plan, PlanError, Planned, Reads,
    Size,
};
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, Origin, VertexId};
use scx_make::polyhedron;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Blend, Section};
use scx_surface::{Plane, Surface};

/// Whether the size asked is one length all along its edge: a line's chamfer then has one section.
fn steady(size: &Size) -> bool {
    match size {
        Size::Law(law) => law.constant().is_some(),
        Size::Radius(_) | Size::ChordWidth(_) | Size::Chamfer(_) => true,
    }
}

/// Whether `plan` is one this trim is for: two or more open convex chains of chamfers of steady
/// sizes, some of which turn into each other at vertices whose every other edge is convex too. Read
/// from the plan and the body, before anything is built. `off` is the chain another route takes
/// alone once the others are blended (row `BL63d`): where no corner turns at it the plan is that
/// route's.
///
/// # Errors
///
/// A spent budget, a stop, or an edge that cannot be read.
pub(crate) fn meet(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    off: Option<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    if plan.chains().len() < 2 {
        return Ok(false);
    }
    let mut ends_off: BTreeSet<VertexId> = BTreeSet::new();
    for (i, c) in plan.chains().iter().enumerate() {
        stop.check()?;
        budget.charge(c.chain().links().len() as u64)?;
        let chamfer = c.bend() == Bend::Convex
            && !c.chain().is_closed()
            && c.chain().one_edge_each().is_ok()
            && (asks.get(c.ask())).is_some_and(|a| a.section == Section::Chord && steady(&a.size));
        if !chamfer {
            return Ok(false);
        }
        if off == Some(i) {
            let edges = c.chain().links().iter().filter_map(|l| body.edge(l.lead()));
            ends_off.extend(edges.flat_map(scx_brep::Edge::ends));
        }
    }
    let size = asks.iter().map(|a| a.size.scale().mm()).fold(0.0, f64::max);
    let (mut turns, mut at_off) = (false, false);
    for c in plan.corners() {
        stop.check()?;
        budget.charge(1)?;
        match c.kind() {
            CornerKind::End(_) | CornerKind::Join(_) => {}
            CornerKind::Turn => {
                turns = true;
                at_off |= ends_off.contains(&c.vertex());
                for &e in c.others() {
                    if character(body, e, size, budget, stop)? != Character::Sharp(Bend::Convex) {
                        return Ok(false);
                    }
                }
            }
            _ => return Ok(false),
        }
    }
    Ok(turns && (off.is_none() || at_off))
}

/// One chain's region and what is made of it.
struct Region {
    solid: Brep,
    /// Its face the chamfer is.
    round: FaceId,
    edge: EdgeId,
    chain: usize,
    ask: usize,
    blend: Blend,
    /// The sheet's largest distance from its sections; `None` where it is exact.
    off: Option<f64>,
}

/// The chamfers of `plan` ([`meet`]) taken away from `body`; `None` where one's region is not made,
/// a Boolean does not finish, or the result keeps a face of a region that is no chamfer: no other
/// route is tried after it. All of its work is charged to `budget`, that of what comes to nothing too.
///
/// # Errors
///
/// A spent budget or a stop; [`InsertError::InTheWay`]; [`crate::room::room`]'s.
pub(crate) fn corners_trim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    (reads, promotes): (Reads<'_>, bool),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    #[cfg(test)]
    seen::enter(seen::Route::Corners, cx.stop);
    let tolerance = cx.doc.resolution().approx();
    let mut regions = Vec::with_capacity(plan.chains().len());
    for (chain, planned) in plan.chains().iter().enumerate() {
        let Some(ask) = asks.get(planned.ask()) else {
            return Ok(None);
        };
        let links = planned.chain().links();
        cx.stop.check()?;
        budget.charge(links.len() as u64)?;
        let alone = [BlendAsk {
            edges: links.iter().flat_map(|l| l.pieces().iter()).collect(),
            size: ask.size.clone(),
            section: ask.section,
        }];
        // both feet on their faces carried on from the start, so that the sections run on past the
        // corners, out of the material
        let mut faces: Vec<FaceId> = (links.iter())
            .flat_map(|l| l.pieces().faces(body))
            .collect();
        faces.sort_unstable();
        faces.dedup();
        let &[f0, f1] = faces.as_slice() else {
            return Ok(None);
        };
        let past = match crate::plan::plan_continuing(
            body,
            &alone,
            [f0, f1],
            [None; 2],
            tolerance,
            budget,
            cx.stop,
            reads,
            promotes,
        ) {
            Ok(p) => p,
            Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
                return Err(InsertError::Plan(e));
            }
            Err(_) => return Ok(None),
        };
        let [one] = past.chains() else {
            return Ok(None);
        };
        let Some(region) = region(body, one, (chain, planned.ask()), budget, cx)? else {
            return Ok(None);
        };
        regions.push(region);
    }
    let picked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    budget.charge(picked.len() as u64)?;
    let Some((at, changes)) = taken_away(body, &regions, &picked, budget, cx)? else {
        return Ok(None);
    };
    let table: Vec<Owned> = regions
        .iter()
        .map(|r| Owned::one(r.round, r.edge))
        .collect();
    let (changes, rounds) = own_tools(changes, &table);
    let by_edge: BTreeMap<EdgeId, &Region> = regions.iter().map(|r| (r.edge, r)).collect();
    let (mut made, mut offs) = (Vec::new(), Vec::new());
    for (f, os) in &changes.faces.created {
        cx.stop.check()?;
        budget.charge(1)?;
        if !rounds.contains(f) || at.face(*f).is_none() {
            continue;
        }
        let Some(r) = os.iter().find_map(|o| match o {
            Origin::Edge(e) => by_edge.get(e),
            _ => None,
        }) else {
            return Ok(None);
        };
        offs.extend(r.off.map(|off| (*f, off)));
        made.push(MadeFace {
            face: *f,
            edge: r.edge,
            chain: r.chain,
            ask: r.ask,
            blend: MadeBlend::Rolled(r.blend.clone()),
        });
    }
    if made.is_empty() {
        return Ok(None);
    }
    made.sort_by_key(|m| m.chain);
    // every sheet's accuracy written in one edit: its faces' uses, and the edges finished with it
    cx.stop.check()?;
    let uses = offs.iter().filter_map(|(f, _)| at.face(*f));
    let uses: usize = uses.map(|f| f.uses().count()).sum();
    budget.charge((uses + at.edges().len()) as u64)?;
    let Some(at) = recorded(&at, &offs, cx) else {
        return Ok(None);
    };
    crate::room::room(&at, &changes, &made, &[], budget, cx)?;
    Ok(Some((at, changes, made, Vec::new())))
}

/// `regions` taken away from `body` one after the other, the faces of the `k`th the composed
/// edit's operand `k + 1`; `None` where a Boolean does not finish, the part is taken whole or comes
/// apart, or a face of a region that is not its chamfer is left standing, one a later region cut
/// into pieces too: that region stopped within the material.
///
/// # Errors
///
/// A spent budget or a stop; [`InsertError::InTheWay`].
fn taken_away(
    body: &Brep,
    regions: &[Region],
    picked: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    let picks = |e: EdgeId| picked.contains(&e);
    for (k, r) in regions.iter().enumerate() {
        cx.stop.check()?;
        budget.charge(1)?;
        let done = match crate::set_aside::cut_of(&at, &picks, &r.solid, Some(budget), cx) {
            Ok(Some(done)) => done,
            Ok(None) => return Err(InsertError::InTheWay { edge: r.edge }),
            Err(e) if crate::carry_on::stops(e.kind()) => {
                return Err(crate::carry_on::stopped(e.kind(), cx));
            }
            Err(_) => return Ok(None),
        };
        let own = u32::try_from(k + 1).unwrap_or(u32::MAX);
        let renumber = |o: Operand| {
            if o.raw() == 1 {
                Operand::from_raw(own)
            } else {
                o
            }
        };
        // the two edits' lists walked once to be one
        budget.charge(done.changes.faces.created.len() as u64)?;
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, renumber),
        });
        at = done.body;
        #[cfg(test)]
        seen::cut_made(cx.stop);
    }
    cx.stop.check()?;
    let changes = changes.unwrap_or_default();
    // the part taken whole, or come apart: read once all are taken, since what one leaves standing
    // alone the next may take
    budget.charge((body.regions().count() + at.regions().count()) as u64)?;
    if solids(&at) != solids(body) {
        return Ok(None);
    }
    // a piece of such a face comes from it in the composed edit
    let stray = |o: &Origin| match *o {
        Origin::Operand(op, Entity::Face(f)) => op
            .index()
            .checked_sub(1)
            .and_then(|i| regions.get(i))
            .is_some_and(|r| r.round != f),
        _ => false,
    };
    for (f, os) in &changes.faces.created {
        cx.stop.check()?;
        budget.charge(1)?;
        if at.face(*f).is_some() && os.iter().any(stray) {
            return Ok(None);
        }
    }
    Ok(Some((at, changes)))
}

/// The region of the lone chain `planned`, traced past its faces, named by the `chain` and `ask` of
/// the plan the caller asked; `None` where a section does not solve or the solid is not made.
fn region(
    body: &Brep,
    planned: &Planned,
    (chain, ask): (usize, usize),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Region>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some(trace) = planned.trace() else {
        return Ok(None);
    };
    // each link's run looked for among the trace's, here and twice more below
    let runs = trace
        .runs()
        .len()
        .saturating_mul(planned.chain().links().len());
    cx.stop.check()?;
    budget.charge(3 * runs as u64)?;
    let Some(first) = planned.chain().links().first() else {
        return Ok(None);
    };
    let Some(blend) = (trace.runs().iter())
        .find(|r| first.pieces().same(r.pieces()))
        .map(|r| r.blend().clone())
    else {
        return Ok(None);
    };
    let lone = started(body, planned.chain(), trace, None, tol, budget, cx)?;
    let Some((runs, stations, corners)) = lone else {
        return Ok(None);
    };
    let Some((ends, faces)) = ends_of(body, planned.chain(), trace) else {
        return Ok(None);
    };
    let chords = in_order(&runs, &stations, tol);
    let Some(middle) = chords.get(chords.len() / 2) else {
        return Ok(None);
    };
    let mut cuts = [None; 2];
    for (cut, v) in cuts.iter_mut().zip(ends) {
        *cut = end_cut(body, v, &faces, mid(middle), budget, cx)?;
    }
    let edge = first.lead();
    let made = |solid, round, off| Region {
        solid,
        round,
        edge,
        chain,
        ask,
        blend,
        off,
    };
    if planned.chain().links().len() == 1
        && let Some(line) = along_planes(body, edge, middle, budget, cx)?
    {
        let [Some(a), Some(b)] = ends.map(|v| body.vertex(v).map(scx_brep::Vertex::point)) else {
            return Ok(None);
        };
        // the line's way from the chain's start to its end
        let way = if (b - a).dot(line) < 0.0 {
            line * -1.0
        } else {
            line
        };
        let Some((at, rings)) = prism(middle, way, [a, b], cuts) else {
            return Ok(None);
        };
        let solid = match on_balance(budget, cx, |cx| polyhedron(&at, &rings, cx), |_| 0)? {
            Ok(made) => made.body,
            Err(e) if crate::carry_on::stops(e.kind()) => {
                return Err(crate::carry_on::stopped(e.kind(), cx));
            }
            Err(_) => return Ok(None),
        };
        let all: Vec<Point3> = solid.vertices().map(scx_brep::Vertex::point).collect();
        let Some(solid) = cut_off(&solid, &all, [middle, middle], cuts, budget, cx)? else {
            return Ok(None);
        };
        let round = chord_wall(&solid, mid(middle), true, tol, budget, cx)?;
        return Ok(round.map(|round| made(solid, round, None)));
    }
    // a run goes on far past its edge, where its sheet need not settle: no farther than the first
    // station wholly past the plane that cuts it off, or wholly outside the body's box
    // perf: PF11521: the first stations solved once more over the part kept
    let over = match (runs.as_slice(), stations.as_slice()) {
        ([(_, forward)], [st]) => {
            let cuts = if *forward { cuts } else { [cuts[1], cuts[0]] };
            budget.charge(st.len() as u64)?;
            within(st, cuts, body.bounding_box())
        }
        _ => None,
    };
    let kept = match over {
        None => Some((runs, stations, corners)),
        Some(_) => started(body, planned.chain(), trace, over, tol, budget, cx)?,
    };
    let Some((runs, stations, corners)) = kept else {
        return Ok(None);
    };
    let chords = in_order(&runs, &stations, tol);
    let Some(shares) = unfolded(&chords, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(lofted) = sheet(
        body,
        &runs,
        stations,
        &corners,
        shares,
        (tol, Share::One),
        budget,
        cx,
    )?
    else {
        return Ok(None);
    };
    let [Some(first), Some(last)] = [chords.first(), chords.last()] else {
        return Ok(None);
    };
    let whole = &lofted.lofted.body;
    let Some(solid) = cut_off(whole, &lofted.all, [first, last], cuts, budget, cx)? else {
        return Ok(None);
    };
    let round = chord_wall(&solid, lofted.middle, true, tol, budget, cx)?;
    Ok(round.map(|round| made(solid, round, Some(lofted.off))))
}

/// How far the sections `chords` may run past their feet and beyond the edge for the loft's walls to
/// go on as the edge does: the foot itself stands still at the rim's bend, and a chord run past it
/// stands still sooner. From [`SHARES`], each halved until no step of its corners from a section to
/// the next is less than half the step of the foot, or of the edge, it runs past. Read from the
/// sections, before any loft; `None` where a foot itself does not go on.
///
/// # Errors
///
/// A spent budget or a stop.
fn unfolded(
    chords: &[Chord],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Shares>, InsertError> {
    const NONE: Shares = Shares {
        feet: 0.0,
        apex: 0.0,
    };
    // each section's corners at the shares, along the way to the next
    let mut steps = |shares: Shares, corners: &[usize]| -> Result<Option<Vec<f64>>, InsertError> {
        stop.check()?;
        budget.charge(chords.len() as u64)?;
        let mut out = Vec::with_capacity(corners.len() * chords.len());
        for w in chords.windows(2) {
            let [a, b] = w else { return Ok(None) };
            let way = mid(b) - mid(a);
            let (Some(p), Some(q)) = (triangle_by(a, shares), triangle_by(b, shares)) else {
                return Ok(None);
            };
            for &k in corners {
                let (Some(p), Some(q)) = (p.get(k), q.get(k)) else {
                    return Ok(None);
                };
                out.push((*q - *p).dot(way));
            }
        }
        Ok(Some(out))
    };
    let mut halved = |corners: &[usize]| -> Result<Option<Shares>, InsertError> {
        let Some(own) = steps(NONE, corners)? else {
            return Ok(None);
        };
        if own.iter().any(|&x| x.is_nan() || x <= 0.0) {
            return Ok(None);
        }
        for k in 0..=13 {
            let f = scx_num::fmath::powi(0.5, k);
            let shares = Shares {
                feet: SHARES.feet * f,
                apex: SHARES.apex * f,
            };
            let on = steps(shares, corners)?
                .is_some_and(|s| s.iter().zip(&own).all(|(&x, &own)| x >= 0.5 * own));
            if on {
                return Ok(Some(shares));
            }
        }
        Ok(None)
    };
    let (Some(feet), Some(apex)) = (halved(&[0, 1])?, halved(&[2])?) else {
        return Ok(None);
    };
    Ok(Some(Shares {
        feet: feet.feet,
        apex: apex.apex,
    }))
}

/// The part of the run of the stations `st` from the last one before its middle that the plane
/// `cuts[0]` cuts off whole to the first one after it that `cuts[1]` does, or that lies on the outer
/// side of one of the faces of the body's box `held`: a steep wall's sections go round the bore and
/// never pass its end's plane. An end without such a station is the run's own. `None` where that is
/// all of it.
///
/// A station is past where all of its triangle at [`SHARES`] is on the outer side of that one plane.
/// The triangle at any smaller shares ([`unfolded`]) lies within that one: its feet are on the chord
/// run on by the larger, its apex between the chord's middle and the larger's.
fn within(st: &[(f64, Chord)], cuts: [Option<Cut>; 2], held: Option<Extent3d>) -> Option<[f64; 2]> {
    let outside = |at: &[Point3; 3]| {
        held.is_some_and(|b| {
            let (lo, hi) = (b.min(), b.max());
            at.iter().all(|p| p.x < lo.x)
                || at.iter().all(|p| p.x > hi.x)
                || at.iter().all(|p| p.y < lo.y)
                || at.iter().all(|p| p.y > hi.y)
                || at.iter().all(|p| p.z < lo.z)
                || at.iter().all(|p| p.z > hi.z)
        })
    };
    let past = |(_, c): &(f64, Chord), cut: Option<Cut>| {
        triangle(c).is_some_and(|at| {
            let off = |k: Cut| at.iter().all(|&p| (p - k.at).dot(k.normal) < 0.0);
            cut.is_some_and(off) || outside(&at)
        })
    };
    let (before, after) = st.split_at(st.len() / 2);
    let first = before.iter().rev().find(|&x| past(x, cuts[0]));
    let last = after.iter().find(|&x| past(x, cuts[1]));
    let (lo, hi) = (
        first.or_else(|| st.first())?.0,
        last.or_else(|| st.last())?.0,
    );
    (st.first()?.0 < lo || hi < st.last()?.0).then_some([lo, hi])
}

/// `whole`, whose points are `all` and whose end sections are `ends`, cut at the planes `cuts`; an
/// end without one stands as it is.
fn cut_off(
    whole: &Brep,
    all: &[Point3],
    ends: [&Chord; 2],
    cuts: [Option<Cut>; 2],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    if cuts.iter().all(Option::is_none) {
        return Ok(Some(whole.clone()));
    }
    budget.charge(all.len() as u64)?;
    // the other end's plane turned round and moved clear of every point
    let clear = |cut: Option<Cut>, other: Option<Cut>, end: &Chord| {
        cut.or_else(|| clear_of(all, mid(end), other?))
    };
    // both ends on one plane (a rim that starts and ends on one flat) are cut by it once
    let once = |[a, b]: [Cut; 2]| {
        a.normal.cross(b.normal).length() <= 1e-9 && a.normal.dot(b.normal) > 0.0
    };
    let cuts = match cuts {
        [Some(a), Some(b)] if once([a, b]) => {
            // the farther in of the two, no more than a rounding apart where the faces are one
            let first = if (a.at - b.at).dot(a.normal) > 0.0 {
                a
            } else {
                b
            };
            [Some(first), None]
        }
        cuts => cuts,
    };
    let [Some(a), Some(b)] = [
        clear(cuts[0], cuts[1], ends[0]),
        clear(cuts[1], cuts[0], ends[1]),
    ] else {
        return Ok(None);
    };
    between_ends(whole, all, [a, b], Share::One, budget, cx)
}

/// The plane of `face`: its own, or that of a net proved flat within the approximation over all of
/// the face ([`crate::flat::proved_plane`]); `None` for another surface, and for a net whose face
/// runs past the net's own end ([`on_net`]), where nothing tells how it goes on.
///
/// # Errors
///
/// A spent budget or a stop.
fn plane_of(
    body: &Brep,
    face: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Plane>, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    if let Surface::Nurbs(net) = f.surface() {
        cx.stop.check()?;
        budget.charge(f.uses().count() as u64)?;
        let over = f.uv_uncut();
        if !over.is_some_and(|o| on_net(&f.surface().domain(), net, &o)) {
            return Ok(None);
        }
    }
    let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
        return Ok(None);
    };
    crate::flat::proved_plane(body, face, acc, budget, cx.stop)
        .map_err(|h| InsertError::Plan(h.into()))
}

/// How far past a net's end a face's box may run by the rounding of its loops, as a share of the
/// net's last span there: a polynomial of the degrees nets have grows by a millionth over it.
const PAST_NET: f64 = 1e-9;

/// Whether the box `over` of a face's loops stays on `net`, whose domain is `domain`, but for that
/// rounding. Past an end it is bounded at, the net's last span would run on as a polynomial: one
/// that rises by `e` over its width `h` has risen by 101 `e` at 100 `h` past it.
fn on_net(domain: &UvDomain, net: &NurbsSurface<3>, over: &Extent2d) -> bool {
    let ends = [
        (ParamAxis::U, domain.u, over.x_min(), over.x_max()),
        (ParamAxis::V, domain.v, over.y_min(), over.y_max()),
    ];
    ends.into_iter().all(|(axis, d, lo, hi)| {
        let ParamDomain::Bounded(d) = d else {
            return true;
        };
        let knots = net.knot_vector(axis).knots();
        let first = knots.iter().find(|&&k| k > d.min()).map(|k| k - d.min());
        let last = knots
            .iter()
            .rev()
            .find(|&&k| k < d.max())
            .map(|k| d.max() - k);
        first.is_some_and(|h| lo >= d.min() - PAST_NET * h)
            && last.is_some_and(|h| hi <= d.max() + PAST_NET * h)
    })
}

/// The plane of the one face at `v` that is not among `chain_faces`, a flat net's too, its normal
/// turned toward `keep`; `None` where there is no such face or it is not flat.
///
/// # Errors
///
/// A spent budget or a stop.
fn end_cut(
    body: &Brep,
    v: VertexId,
    chain_faces: &[FaceId],
    keep: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Cut>, InsertError> {
    let beside = body.vertex(v).map_or(0, |v| v.edges().count());
    cx.stop.check()?;
    budget.charge(beside.saturating_mul(chain_faces.len().max(1)) as u64)?;
    let Some(end) = end_face(body, v, chain_faces) else {
        return Ok(None);
    };
    let Some(plane) = plane_of(body, end, budget, cx)? else {
        return Ok(None);
    };
    let (at, n) = (plane.frame().origin(), Vec3::from(plane.frame().z()));
    let normal = if (keep - at).dot(n) < 0.0 {
        n * -1.0
    } else {
        n
    };
    Ok(Some(Cut { at, normal }))
}

/// The unit direction of `edge` where it is a line between two planes and both feet of its section
/// `c` stand on them within the approximation: a chamfer of a steady size then has that one section
/// all along. A foot past the end of a net proved flat over its face alone need not be on the plane.
///
/// # Errors
///
/// A spent budget or a stop.
fn along_planes(
    body: &Brep,
    edge: EdgeId,
    c: &Chord,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, InsertError> {
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    if !matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    ) {
        return Ok(None);
    }
    let tol = cx.doc.resolution().approx().mm();
    let mut planes = Vec::with_capacity(2);
    for f in e.fins() {
        let Some(plane) = plane_of(body, f.face, budget, cx)? else {
            return Ok(None);
        };
        planes.push(plane);
    }
    let on = |p: Point3, plane: &Plane| {
        (p - plane.frame().origin())
            .dot(Vec3::from(plane.frame().z()))
            .abs()
            <= tol
    };
    let ([a, b], [f0, f1]) = (planes.as_slice(), c.feet) else {
        return Ok(None);
    };
    if !((on(f0, a) && on(f1, b)) || (on(f0, b) && on(f1, a))) {
        return Ok(None);
    }
    Ok(crate::crease::unit(e.end().point() - e.start().point()))
}

/// The prism of the section `c` along the line from `ends[0]` to `ends[1]`, unit `way`, square to it
/// at both ends: each past the line's end by the way the farther foot stands from the line, and
/// past every corner's way to that end's plane of `cuts`, which is left to cut it.
fn prism(
    c: &Chord,
    way: Vec3,
    ends: [Point3; 2],
    cuts: [Option<Cut>; 2],
) -> Option<(Vec<Point3>, Vec<Vec<usize>>)> {
    let tri = triangle(c)?;
    let from_line = |p: Point3| {
        let d = p - ends[0];
        (d - way * d.dot(way)).length()
    };
    let past = c.feet.into_iter().map(from_line).fold(0.0, f64::max);
    let mut at = Vec::with_capacity(6);
    for ((end, cut), out) in ends.into_iter().zip(cuts).zip([-1.0, 1.0]) {
        let mut reach = 0.0;
        if let Some(cut) = cut {
            for p in tri {
                let t = (cut.at - p).dot(cut.normal) / way.dot(cut.normal);
                reach = f64::max(reach, (p + way * t - end).dot(way) * out);
                if !t.is_finite() {
                    return None;
                }
            }
        }
        let over = end + way * (out * (reach + past));
        at.extend(tri.map(|p| p + way * (over - p).dot(way)));
    }
    let rings = vec![
        vec![0, 1, 2],
        vec![3, 4, 5],
        vec![0, 1, 4, 3],
        vec![1, 2, 5, 4],
        vec![2, 0, 3, 5],
    ];
    let rings = oriented(&at, rings);
    Some((at, rings))
}

/// The plane that faces `other`, past every one of the points `all`: it cuts nothing off.
fn clear_of(all: &[Point3], end: Point3, other: Cut) -> Option<Cut> {
    let normal = crate::crease::unit(other.normal * -1.0)?;
    let from = all.iter().map(|p| (*p - end).dot(normal));
    let (least, most) = from.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), d| {
        (a.min(d), b.max(d))
    });
    (most > least).then(|| Cut {
        at: end + normal * (least - (most - least)),
        normal,
    })
}

/// What the tests count and set in a blend, by the address of its stop.
#[cfg(test)]
pub(crate) mod seen {
    use std::sync::{Mutex, PoisonError};

    use scx_num::budget::Stop;

    /// A route entered.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub(crate) enum Route {
        /// The trim here.
        Corners,
        /// The one after the other chains (row `BL63d`).
        OthersFirst,
    }

    static ENTERED: Mutex<Vec<(usize, Route)>> = Mutex::new(Vec::new());
    /// After how many more regions taken away the stop is set.
    static STOP_AFTER: Mutex<Vec<(usize, u32)>> = Mutex::new(Vec::new());

    fn at(stop: &Stop) -> usize {
        std::ptr::from_ref(stop).addr()
    }

    /// `route` is entered under `stop`.
    pub(crate) fn enter(route: Route, stop: &Stop) {
        let mut all = ENTERED.lock().unwrap_or_else(PoisonError::into_inner);
        all.push((at(stop), route));
    }

    /// The routes entered under `stop` since this was last asked.
    pub(super) fn taken(stop: &Stop) -> Vec<Route> {
        let mut all = ENTERED.lock().unwrap_or_else(PoisonError::into_inner);
        let mine = all.extract_if(.., |(key, _)| *key == at(stop));
        mine.map(|(_, route)| route).collect()
    }

    /// `stop` set once `cuts` more regions are taken away; never at 0.
    pub(super) fn stop_after(cuts: u32, stop: &Stop) {
        let mut all = STOP_AFTER.lock().unwrap_or_else(PoisonError::into_inner);
        all.retain(|(key, _)| *key != at(stop));
        if cuts > 0 {
            all.push((at(stop), cuts));
        }
    }

    /// A region is taken away.
    pub(super) fn cut_made(stop: &Stop) {
        let mut all = STOP_AFTER.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((_, left)) = all.iter_mut().find(|(key, _)| *key == at(stop)) {
            *left = left.saturating_sub(1);
            if *left == 0 {
                stop.set();
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_mass::{RelAccuracy, volume};
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::blend::{LawRound, Measure};

    use super::*;
    use crate::{BlendOptions, Chamfer, EdgeLaw};

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>, &Stop) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
            &stop,
        )
    }

    fn vol(b: &Brep) -> f64 {
        let near = RelAccuracy::new(1e-12).unwrap();
        let (mut scratch, mut free) = (Scratch::new(), Budget::unlimited());
        volume(b, near, &mut scratch, &mut free, &Stop::new())
            .unwrap()
            .value
    }

    fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&at, size.map(mm), cx).unwrap().body
    }

    /// What lies past `x = 7` of a post of radius 10, 20 high: its top rim is an arc of a quarter of a
    /// turn and a line that meet at two sharp corners.
    fn post() -> Brep {
        with_cx(|cx, _| {
            let turned = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X * -1.0).unwrap();
            let round = scx_make::cylinder(&turned, mm(10.0), mm(20.0), cx)
                .unwrap()
                .body;
            let past = block([-13.0, -20.0, -5.0], [20.0, 40.0, 30.0], cx);
            boolean(&round, &past, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        })
    }

    /// The arc and the line of the rim of [`post`] at height `z`.
    fn rim(b: &Brep, z: f64) -> [EdgeId; 2] {
        let of = |line: bool| {
            let on = |e: &scx_brep::Edge<'_>| {
                let level = [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point().z - z).abs() < 1e-9);
                let straight = matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                );
                level && straight == line
            };
            b.edges().find(on).unwrap().id()
        };
        [of(false), of(true)]
    }

    fn chamfer(e: EdgeId, size: Size) -> BlendAsk {
        BlendAsk {
            edges: vec![e],
            size,
            section: Section::Chord,
        }
    }

    fn equal(d: f64) -> Size {
        Size::Chamfer(Chamfer::Equal(mm(d)))
    }

    fn planned(b: &Brep, asks: &[BlendAsk]) -> Plan {
        crate::plan::plan(b, asks, mm(1e-5), &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    fn takes(b: &Brep, asks: &[BlendAsk], off: Option<usize>) -> bool {
        let (mut free, go) = (Budget::unlimited(), Stop::new());
        meet(b, &planned(b, asks), asks, off, &mut free, &go).unwrap()
    }

    /// Review 1381V: a straight edge between planes has one section only where its size is one. The
    /// chord of a length going from 1 to 2 along it is not the middle one's prism, so the plan is not
    /// this trim's, whichever edge is asked first; the same law with one value is.
    #[test]
    fn a_size_that_varies_along_a_line_is_not_taken() {
        let b = post();
        let [arc, line] = rim(&b, 20.0);
        let from = b.edge(line).unwrap().start().id();
        let law = |to: f64| {
            let ends = [mm(1.0), mm(to)];
            Size::law(
                EdgeLaw::new(Measure::ChordWidth, LawRound::CrossSection, &ends, from).unwrap(),
            )
        };
        for (size, taken) in [(equal(1.0), true), (law(1.0), true), (law(2.0), false)] {
            let (a, l) = (chamfer(arc, equal(1.0)), chamfer(line, size.clone()));
            for asks in [[a.clone(), l.clone()], [l.clone(), a.clone()]] {
                assert_eq!(takes(&b, &asks, None), taken, "{size:?}");
            }
        }
    }

    /// The plan is one route's: a chain off its face that no corner turns at is blended after the
    /// others, one that a corner turns at with them here.
    #[test]
    fn a_plan_with_a_turn_is_one_routes() {
        let b = post();
        let ([arc, line], [_, foot]) = (rim(&b, 20.0), rim(&b, 0.0));
        let asks = [arc, line, foot].map(|e| chamfer(e, equal(1.0)));
        for (off, taken) in [
            (None, true),
            (Some(0), true),
            (Some(1), true),
            (Some(2), false),
        ] {
            assert_eq!(takes(&b, &asks, off), taken, "{off:?}");
        }
    }

    /// The trim run on `grant` units, the stop set after `cuts` regions are taken away (never at 0):
    /// what came of it, and what it spent.
    fn trim(grant: u64, cuts: u32) -> (Result<Option<Creased>, InsertError>, u64) {
        let b = post();
        let asks = rim(&b, 20.0).map(|e| chamfer(e, equal(0.5)));
        let plan = planned(&b, &asks);
        with_cx(|cx, stop| {
            seen::stop_after(cuts, stop);
            let mut budget = Budget::new(grant);
            let opts = BlendOptions::default();
            let reads = (opts.reads(cx.settings.proofs), true);
            let got = corners_trim(&b, &plan, &asks, reads, &mut budget, cx);
            seen::stop_after(0, stop);
            assert!(cx.scratch.charged() <= budget.used());
            assert_eq!(cx.scratch.unreported(), 0);
            (got, budget.used())
        })
    }

    /// Where both routes build, one body: the rim's two chamfers of 0.5 mitred, and taken away in turn.
    /// All of the work is on the caller's budget: a part of it ends the trim in
    /// the budget's answer, and a stop set once a region is taken away in the stop's.
    #[test]
    fn the_whole_trim_is_paid_for_and_stopped() {
        let b = post();
        let asks = rim(&b, 20.0).map(|e| chamfer(e, equal(0.5)));
        let mitred =
            with_cx(|cx, _| crate::insert::blend_once(&b, &asks, &BlendOptions::default(), cx))
                .unwrap();
        let (got, whole) = trim(u64::MAX, 0);
        let (at, _, made, _) = got.unwrap().unwrap();
        assert_eq!(made.len(), 2);
        let (a, m) = (vol(&at), vol(&mitred.done.body));
        assert!((a - m).abs() < 1e-4, "{a} {m}");
        assert!(trim(whole, 0).0.unwrap().is_some());
        for grant in [0, 1, whole / 4, whole / 3, whole / 2, whole - whole / 8] {
            let (got, spent) = trim(grant, 0);
            assert!(
                matches!(&got, Err(e) if e.kind() == ErrorKind::Exhausted),
                "{grant}"
            );
            assert!(spent > grant, "{spent} of {grant}");
        }
        // one unit short, a step inside may do without a second look: the budget's answer, or the body
        let (got, spent) = trim(whole - 1, 0);
        match got {
            Err(e) => assert!(e.kind() == ErrorKind::Exhausted && spent >= whole, "{e:?}"),
            Ok(made) => {
                assert!(spent < whole, "{spent} of {whole}");
                assert!((vol(&made.unwrap().0) - a).abs() < 1e-9);
            }
        }
        for cuts in [1, 2] {
            let (got, spent) = trim(u64::MAX, cuts);
            assert!(
                matches!(&got, Err(e) if e.kind() == ErrorKind::Cancelled),
                "{cuts}"
            );
            assert!(spent < whole, "{spent} of {whole}");
        }
    }

    /// A wedge off the edge `x = 0, z = 10` of a block of 10, from outside it to `y = to`, its chamfer
    /// 3 back; and a bore along `y` through the middle of that wedge's end.
    fn wedge_and_bore(to: f64, cx: &mut Cx<'_>) -> [(Brep, FaceId); 2] {
        let at: Vec<Point3> = [-1.0, to]
            .into_iter()
            .flat_map(|y| {
                [(-1.0, 6.0), (4.0, 11.0), (-1.0, 11.0)].map(|(x, z)| Point3::new(x, y, z))
            })
            .collect();
        let sides = vec![
            vec![0, 1, 2],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ];
        let wedge = polyhedron(&at, &oriented(&at, sides), cx).unwrap().body;
        let leaning = |f: &scx_brep::Face<'_>| {
            matches!(f.surface(), Surface::Plane(p) if {
                let n = Vec3::from(p.frame().z());
                n.x.abs() > 0.5 && n.z.abs() > 0.5
            })
        };
        let chord = wedge.faces().find(leaning).unwrap().id();
        let along = Frame::new(Point3::new(1.0, -1.0, 9.0), Vec3::Y, Vec3::X).unwrap();
        let bore = scx_make::cylinder(&along, mm(1.2), mm(12.0), cx)
            .unwrap()
            .body;
        let curved = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let wall = bore.faces().find(curved).unwrap().id();
        [(wedge, chord), (bore, wall)]
    }

    /// A region that stops within the material is refused, though a later one cuts the end it left
    /// into two pieces; one that runs through is not. A refused one is paid for as well.
    #[test]
    fn a_region_that_stops_short_is_refused_and_paid_for() {
        let b = post();
        let asks = rim(&b, 20.0).map(|e| chamfer(e, equal(1.0)));
        let plan = planned(&b, &asks);
        let blend = plan.chains()[0].trace().unwrap().runs()[0].blend().clone();
        let cut = |to: f64, count: usize, grant: u64| {
            with_cx(|cx, _| {
                let block = block([0.0; 3], [10.0; 3], cx);
                let edge = block.edges().next().unwrap().id();
                let regions: Vec<Region> = wedge_and_bore(to, cx)
                    .into_iter()
                    .take(count)
                    .enumerate()
                    .map(|(chain, (solid, round))| Region {
                        solid,
                        round,
                        edge,
                        chain,
                        ask: chain,
                        blend: blend.clone(),
                        off: None,
                    })
                    .collect();
                let mut budget = Budget::new(grant);
                let picked = BTreeSet::from([edge]);
                let got = taken_away(&block, &regions, &picked, &mut budget, cx);
                (got.map(|x| x.map(|(at, _)| vol(&at))), budget.used())
            })
        };
        let (through, _) = cut(11.0, 1, u64::MAX);
        assert!((through.unwrap().unwrap() - 955.0).abs() < 1e-9);
        assert!(cut(11.0, 2, u64::MAX).0.unwrap().is_some());
        let (_, first) = cut(5.0, 1, u64::MAX);
        for count in [1, 2] {
            let (short, whole) = cut(5.0, count, u64::MAX);
            assert!(short.unwrap().is_none(), "{count}");
            assert!(cut(5.0, count, whole).0.unwrap().is_none(), "{count}");
            for grant in [first / 2, first - 1, whole - 1] {
                let (got, spent) = cut(5.0, count, grant);
                assert!(
                    matches!(&got, Err(e) if e.kind() == ErrorKind::Exhausted),
                    "{count} {grant}"
                );
                assert!(spent > grant, "{count}: {spent} of {grant}");
            }
        }
    }

    /// Review 1381V: a run ends at a station only where all of its triangle, the apex too, is on one
    /// outer side: at `y = 3` the chord is out of the box, the edge and the apex are not.
    #[test]
    fn a_run_ends_where_the_whole_section_is_out() {
        let held = Extent3d::from_corners(Point3::new(0.0, -5.0, -5.0), Point3::new(5.0, 5.0, 5.0));
        for last in [-0.5, 0.0] {
            for on_edge in [false, true] {
                let st: Vec<(f64, Chord)> = [2.0, 2.0, 2.0, last, -5.0]
                    .into_iter()
                    .enumerate()
                    .map(|(i, x)| {
                        let y = i as f64;
                        let feet = [Point3::new(x, y, 1.0), Point3::new(x, y, -1.0)];
                        let c = if on_edge { x + 1.0 } else { x - 1.0 };
                        let centre = Point3::new(c, y, 0.0);
                        (
                            y,
                            Chord {
                                centre,
                                feet,
                                on_edge,
                            },
                        )
                    })
                    .collect();
                assert_eq!(within(&st, [None; 2], held), None, "{last} {on_edge}");
                // nor at a plane the chord alone is past
                let plane = Cut {
                    at: Point3::ORIGIN,
                    normal: Vec3::X,
                };
                assert_eq!(
                    within(&st, [None, Some(plane)], None),
                    None,
                    "{last} {on_edge}"
                );
            }
        }
        // a section wholly out ends it: the apex 4 past the chord, or 4 past the edge 1 from it
        for (on_edge, out) in [(false, -4.5), (true, -5.5)] {
            let st: Vec<(f64, Chord)> = [2.0, 2.0, 2.0, out, 2.0]
                .into_iter()
                .enumerate()
                .map(|(i, x)| {
                    let y = i as f64;
                    let feet = [Point3::new(x, y, 1.0), Point3::new(x, y, -1.0)];
                    let c = if on_edge { x + 1.0 } else { x - 1.0 };
                    let centre = Point3::new(c, y, 0.0);
                    (
                        y,
                        Chord {
                            centre,
                            feet,
                            on_edge,
                        },
                    )
                })
                .collect();
            assert_eq!(within(&st, [None; 2], held), Some([0.0, 3.0]), "{on_edge}");
        }
    }

    /// Review 1381V: a net is read as a plane over its own spans alone. A last span of width 0.1
    /// that rises by 1e-6 has risen by 101e-6 at 100 widths past it, so a face past the net's end is
    /// not read, on a net flat all over neither; a rounding past it is.
    #[test]
    fn a_net_is_read_no_farther_than_it_goes() {
        for rise in [0.0, 1e-6] {
            let along = KnotVector::new(1, vec![0.0, 0.0, 0.9, 1.0, 1.0]).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = [(0.0, 0.0), (0.9, 0.0), (1.0, rise)]
                .into_iter()
                .flat_map(|(u, z)| [[u, 0.0, z], [u, 1.0, z]])
                .collect();
            let net = Net::new(3, 2, points).unwrap();
            let net = NurbsSurface::new(along, across, net, None).unwrap();
            let domain = Surface::Nurbs(std::sync::Arc::new(net.clone())).domain();
            let on = |lo: f64, hi: f64| {
                on_net(
                    &domain,
                    &net,
                    &Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap(),
                )
            };
            assert!(on(0.0, 1.0) && on(-1e-15, 1.0 + 1e-15), "{rise}");
            for (lo, hi) in [(0.0, 1.001), (0.0, 11.0), (-0.01, 1.0)] {
                assert!(!on(lo, hi), "{rise}: {lo} {hi}");
            }
        }
    }

    /// The block of the case `angled_corner_block`, its corner cut back by two leaning planes and the
    /// edge between them by a third, with a bore of radius 9 down the corner; on its top a cap of
    /// radius 5, 1 thick, on a stem, cut off 2 from its axis, so that a chamfer of 1.5 of the cap's
    /// arc is off the cap's wall all along. The three arcs of the bore's rim, and the cap's.
    fn angled() -> (Brep, [EdgeId; 4]) {
        let b = with_cx(|cx, _| {
            let ten = 10.0_f64.sqrt();
            let level = |z: f64| {
                let q = (25.0 + 6.0 * 3.0_f64.sqrt()) / 4.0 - (30.0 - z) * 2.0_f64.sqrt() / 4.0;
                let (far, near) = (q + 12.0 / ten, q - 4.0 / ten);
                [
                    (0.0, 4.0 * q),
                    (near, far),
                    (far, near),
                    (4.0 * q, 0.0),
                    (50.0, 0.0),
                    (50.0, 50.0),
                    (0.0, 50.0),
                ]
                .map(|(x, y)| Point3::new(x, y, z))
            };
            let at = [level(9.0), level(30.0)].concat();
            let walls = (0..7).map(|i| vec![i, (i + 1) % 7, 7 + (i + 1) % 7, 7 + i]);
            let sides = [(0..7).collect(), (7..14).collect()]
                .into_iter()
                .chain(walls)
                .collect();
            let part = polyhedron(&at, &oriented(&at, sides), cx).unwrap().body;
            let round = |x: f64, z: f64, r: f64, h: f64, cx: &mut Cx<'_>| {
                let at = Frame::new(Point3::new(x, x, z), Vec3::Z, Vec3::X).unwrap();
                scx_make::cylinder(&at, mm(r), mm(h), cx).unwrap().body
            };
            let op = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| boolean(a, b, op, cx).unwrap().body;
            let part = op(
                &part,
                &round(0.0, 0.0, 9.0, 40.0, cx),
                BooleanOp::Subtract,
                cx,
            );
            let (stem, cap) = (
                round(40.0, 29.0, 2.0, 5.0, cx),
                round(40.0, 34.0, 5.0, 1.0, cx),
            );
            let past = block([42.0, 30.0, 32.0], [10.0, 20.0, 10.0], cx);
            let cap = op(
                &op(&cap, &stem, BooleanOp::Union, cx),
                &past,
                BooleanOp::Subtract,
                cx,
            );
            op(&part, &cap, BooleanOp::Union, cx)
        });
        let arcs: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                let on =
                    |p: Point3| (fmath::hypot(p.x, p.y) - 9.0).abs() < 1e-6 && p.z > 9.0 + 1e-6;
                on(p) && on(q)
            })
            .map(scx_brep::Edge::id)
            .collect();
        let [one, two, three] = arcs[..] else {
            panic!("{arcs:?}")
        };
        let [cap, _] = rim(&b, 35.0);
        (b, [one, two, three, cap])
    }

    /// What `asks` make of `b`, and how often the trim here and the one after the others were entered.
    fn blended(b: &Brep, asks: &[BlendAsk]) -> (Result<f64, InsertError>, [usize; 2]) {
        let (got, entered) = with_cx(|cx, stop| {
            seen::taken(stop);
            let got = crate::insert::blend_once(b, asks, &BlendOptions::default(), cx);
            (got, seen::taken(stop))
        });
        let count = |route| entered.iter().filter(|r| **r == route).count();
        let counts = [count(seen::Route::Corners), count(seen::Route::OthersFirst)];
        (got.map(|x| vol(&x.done.body)), counts)
    }

    /// Review 1381V: one route builds a plan with a turn. The rim's three chamfers take their part and
    /// the cap's, off the face of its wall, its own, in one entry of this trim whatever the order; and where the trim comes to
    /// nothing (at 4.5 a foot runs off the block's floor) the refusal stands, no other route tried.
    #[test]
    fn a_plan_this_trim_takes_goes_to_no_other() {
        let (b, [one, two, three, cap]) = angled();
        let on_cap = chamfer(cap, equal(1.5));
        let whole = vol(&b);
        let (alone, _) = blended(&b, core::slice::from_ref(&on_cap));
        let asks = [one, two, three].map(|e| chamfer(e, equal(2.0)));
        let plan = planned(&b, &[&asks[..], core::slice::from_ref(&on_cap)].concat());
        let turns = plan.corners().iter().any(|c| c.kind() == CornerKind::Turn);
        let offs = plan.overflows().iter();
        let offs = offs
            .filter(|o| matches!(o, crate::Overflow::Off { .. }))
            .count();
        assert_eq!((plan.chains().len(), turns, offs), (4, true, 1));
        let of_cap = whole - alone.unwrap();
        let rim = |d: f64| BlendAsk {
            edges: vec![one, two, three],
            ..chamfer(one, equal(d))
        };
        let (just, entered) = blended(&b, &[rim(2.0)]);
        let just = just.unwrap();
        assert_eq!(entered, [1, 0]);
        assert!(just < whole - 1.0, "{just} of {whole}");
        let each = [one, two, three].map(|e| chamfer(e, equal(2.0)));
        let (each, entered) = blended(&b, &each);
        assert_eq!(entered, [1, 0]);
        assert!((each.unwrap() - just).abs() < 1e-7);
        for asks in [[rim(2.0), on_cap.clone()], [on_cap.clone(), rim(2.0)]] {
            let (both, entered) = blended(&b, &asks);
            assert_eq!(entered, [1, 0]);
            let both = both.unwrap();
            assert!((just - both - of_cap).abs() < 1e-7, "{both}");
        }
        for asks in [vec![rim(4.5)], vec![rim(4.5), on_cap]] {
            let (got, entered) = blended(&b, &asks);
            assert_eq!(entered, [1, 0]);
            let kept = matches!(
                &got,
                Err(InsertError::Unrolled {
                    why: crate::RollWhy::NotLine { .. },
                    ..
                })
            );
            assert!(kept, "{got:?}");
        }
    }
}
