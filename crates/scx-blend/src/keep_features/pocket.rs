// Written for solidcorex. Apache-2.0.
//! A hole that ends inside a boss keeps its end (scx issue 4047).
//!
//! Under a concave blend a boss is taken off with its foot's loop and put back as its own faces closed by the
//! support ([`super::alone`]). A hole drilled from the part's other side up into the boss is bounded by no face
//! of the boss: the boss taken off left the hole's end standing out of the support, and put back it filled the
//! hole up to there, and nothing said so. Under a blend that takes material away, and beside a bore through the
//! boss, the support does not heal over such a hole and the blend was refused.
//!
//! So such a hole is taken off before the features are, and cut again after them, as if it were drilled
//! last. Which hole is asked goes by the material: one of its faces reaches into the boss's box above the
//! support. That chooses a route and proves nothing, and needs not: a hole that only passes the boss by comes back
//! as it was, whole.
//!
//! - **Lifted** ([`hole`]): a hole that is closed but for one mouth, an inner loop of one face, goes with its faces
//!   and that loop, and comes back as the same faces with the mouth for a lid. No geometry is computed for either.
//!   A stepped hole goes step by step, the innermost first.
//! - **Filled** ([`fill_air`]): a hole that is not so (one that runs into a groove, whose mouth lies on a face beside an
//!   asked edge, or that has one itself) stays on the body, and only the air
//!   inside the boss is filled: what the boss closed by its support has that the body does not. The rest of the hole
//!   is blended as it is.
//!
//! A bore open at the boss's top is bounded by faces of the boss and is none of these: it goes on up
//! through the fill (row `PF8695`). So does a hole that runs into such a bore.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, Entity, FaceId, Origin};
use scx_num::extent3d::{Extent3d, Hull3d};
use scx_num::vector3d::Vec3;

use super::alone::{self, Alone, Of};
use super::{
    Column, Feature, KeepError, Kept, Kit, Walk, ahead, carried_over, hole_in, kept_in_steps,
    named_again, op, operand_origins, paid_box, solids,
};
use crate::corner::BlendOptions;
use crate::insert::reported;
use crate::straight_on::{reading, within_budget};
use crate::{BlendAsk, Blended, InsertError};

/// The body with the holes that end inside its bosses taken off or filled.
pub(super) struct Without {
    body: Brep,
    changes: Changes,
    /// What is cut again, in the order it was taken, each with the face it is refused by and with the names of the
    /// body's entities it is made of.
    cuts: Vec<(FaceId, Kit)>,
}

/// A boss of the request and what reaches into it.
struct Reached<'k> {
    boss: &'k Feature,
    /// The faces of the boss and of its own bores.
    own: BTreeSet<FaceId>,
    /// The others whose box meets the boss's above its support.
    by: Vec<FaceId>,
}

/// The bosses of `kept` that faces not their own may reach into (module docs).
///
/// # Errors
///
/// A spent budget and a stop.
fn reached_into<'k>(
    body: &Brep,
    kept: &'k Kept,
    walk: &mut Walk<'_>,
) -> Result<Vec<Reached<'k>>, InsertError> {
    let mut found = Vec::new();
    // each face's box, read once for all the bosses
    let mut boxes: BTreeMap<FaceId, Option<Extent3d>> = BTreeMap::new();
    for boss in &kept.features {
        walk.step()?;
        let Some(Column { frame, .. }) = &boss.column else {
            continue;
        };
        if boxes.is_empty() {
            for face in body.faces() {
                walk.step()?;
                boxes.insert(face.id(), paid_box(face, true, walk)?);
            }
        }
        walk.steps(boss.faces.len())?;
        let mut own: BTreeSet<FaceId> = boss.faces.iter().copied().collect();
        for bore in bores_of(boss, kept) {
            walk.steps(1 + bore.faces.len())?;
            own.extend(bore.faces.iter().copied());
        }
        walk.steps(kept.features.len())?;
        let mut hull = Hull3d::EMPTY;
        let mut whole = true;
        for x in &boss.faces {
            walk.step()?;
            match boxes.get(x) {
                Some(Some(b)) => hull.add_extent(*b),
                _ => whole = false,
            }
        }
        let held = hull.finish().filter(|_| whole);
        let (o, up) = (frame.origin(), Vec3::from(frame.z()));
        let into = |b: Option<Extent3d>| {
            let (Some(held), Some(b)) = (held, b) else {
                return true;
            };
            !b.are_disjoint(&held, 0.0) && b.corners().iter().any(|c| (*c - o).dot(up) > 0.0)
        };
        let mut by = Vec::new();
        for (&face, &b) in &boxes {
            walk.step()?;
            if face != boss.support && !own.contains(&face) && into(b) {
                by.push(face);
            }
        }
        if !by.is_empty() {
            found.push(Reached { boss, own, by });
        }
    }
    Ok(found)
}

/// The bores in the faces of `boss`, features of their own in `kept` ([`super::bores`]).
fn bores_of<'k>(boss: &'k Feature, kept: &'k Kept) -> impl Iterator<Item = &'k Feature> {
    kept.features.iter().filter(|f| {
        f.support != boss.support
            && (f.through.as_ref()).is_some_and(|t| t.base == boss.support)
            && boss.faces.contains(&f.support)
    })
}

/// The hole that `seed` is a face of, with the face its mouth is a loop of, where it can be lifted: every edge of
/// its faces is between two of them or in that one mouth. `None` where one of them is in `not`, an edge is `asked`,
/// it has no mouth or a second one, or one is not told.
///
/// # Errors
///
/// A spent budget and a stop.
fn hole(
    body: &Brep,
    seed: FaceId,
    not: impl Fn(FaceId) -> bool,
    asked: &BTreeSet<EdgeId>,
    walk: &mut Walk<'_>,
) -> Result<Option<(FaceId, Alone)>, InsertError> {
    let mut faces = BTreeSet::from([seed]);
    let mut front = vec![seed];
    let mut mouth: Option<(FaceId, BTreeSet<EdgeId>)> = None;
    while let Some(f) = front.pop() {
        walk.step()?;
        if not(f) {
            return Ok(None);
        }
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        for u in face.uses() {
            walk.step()?;
            let e = u.edge();
            if asked.contains(&e.id()) {
                return Ok(None);
            }
            for fin in e.fins() {
                walk.step()?;
                let g = fin.face;
                let known =
                    |(m, rim): &(FaceId, BTreeSet<EdgeId>)| *m == g && rim.contains(&e.id());
                if faces.contains(&g) || mouth.as_ref().is_some_and(known) {
                    continue;
                }
                match hole_in(body, g, e.id(), walk)? {
                    Some((true, l)) if mouth.is_none() => {
                        let mut rim = BTreeSet::new();
                        for u in l.uses() {
                            walk.step()?;
                            rim.insert(u.edge().id());
                        }
                        mouth = Some((g, rim));
                    }
                    Some((false, _)) => {
                        faces.insert(g);
                        front.push(g);
                    }
                    _ => return Ok(None),
                }
            }
        }
    }
    let Some((on, rim)) = mouth.filter(|(on, _)| !faces.contains(on) && !not(*on)) else {
        return Ok(None);
    };
    let Some(face) = body.face(on) else {
        return Ok(None);
    };
    let mut at = None;
    for (i, l) in face.loops().enumerate() {
        walk.step()?;
        if (l.uses().next()).is_some_and(|u| rim.contains(&u.edge().id())) {
            at = Some(i);
        }
    }
    let Some(at) = at else {
        return Ok(None);
    };
    Ok(alone::of(body, (on, at), faces, walk)?.map(|hole| (on, hole)))
}

/// `body` without the holes that end inside the bosses of `kept`, `None` where there is none.
///
/// # Errors
///
/// [`InsertError::Kept`] where what is left of a hole is not told or a Boolean does not finish; a spent budget
/// and a stop.
pub(super) fn without(
    since: u64,
    body: &Brep,
    asks: &[BlendAsk],
    kept: &Kept,
    cx: &mut Cx<'_>,
) -> Result<Option<Without>, InsertError> {
    let mut done: Option<Without> = None;
    let asked: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    loop {
        let at = done.as_ref().map_or(body, |d| &d.body);
        let step = reading(since, cx, |budget, cx| {
            let walk = &mut Walk::new(budget, cx.stop);
            let reached = reached_into(at, kept, walk)?;
            if reached.is_empty() {
                return Ok(None);
            }
            // a hole's mouth there may lie in a blend's band, under a fill that would close it
            let mut blended = BTreeSet::new();
            for &e in &asked {
                for v in at.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
                    for x in at.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                        walk.step()?;
                        blended.extend(x.fins().map(|fin| fin.face));
                    }
                }
            }
            let mut holes: Vec<(FaceId, Alone)> = Vec::new();
            let mut taken: BTreeSet<FaceId> = BTreeSet::new();
            for r in &reached {
                for &seed in &r.by {
                    walk.step()?;
                    if taken.contains(&seed) {
                        continue;
                    }
                    let not = |f| r.own.contains(&f) || blended.contains(&f);
                    if let Some((on, one)) = hole(at, seed, not, &asked, walk)? {
                        walk.steps(one.faces.len())?;
                        taken.extend(one.faces.iter().copied());
                        holes.push((on, one));
                    }
                }
            }
            if holes.is_empty() {
                return Ok(Some((reached, None)));
            }
            let mut tools = Vec::with_capacity(holes.len());
            for (on, one) in &holes {
                let Some((body, changes)) = alone::solid(at, *on, (one, Of::Air), walk, cx)? else {
                    return Err(not_told(*on, one.faces.iter().copied().collect()));
                };
                tools.push((*on, Kit { body, changes }));
            }
            let of: Vec<(FaceId, &Alone)> = holes.iter().map(|(on, one)| (*on, one)).collect();
            let (left, changes) = alone::without(at, &of, walk, cx)?;
            Ok(Some((reached, Some((left, changes, tools)))))
        })?;
        let Some((reached, lifted)) = step else {
            return Ok(done);
        };
        let Some((left, changes, tools)) = lifted else {
            return fill_air(since, body, asks, (kept, &reached), done, cx);
        };
        let (changes, mut cuts) = match done {
            Some(d) => (d.changes.then(changes, &left, |o| o), d.cuts),
            None => (changes, Vec::new()),
        };
        cuts.extend(tools);
        done = Some(Without {
            body: left,
            changes,
            cuts,
        });
    }
}

fn not_told(support: FaceId, sides: Vec<FaceId>) -> InsertError {
    InsertError::Kept {
        face: support,
        cause: KeepError::SidesNotTold { support, sides },
    }
}

/// `done`, or `body` where nothing is, with the air inside the bosses `reached` filled that are put back as they
/// stand (module docs).
///
/// # Errors
///
/// As [`without`]'s; [`KeepError::SealedCut`] where an asked edge lies in that air.
fn fill_air(
    since: u64,
    body: &Brep,
    asks: &[BlendAsk],
    (kept, reached): (&Kept, &[Reached<'_>]),
    mut done: Option<Without>,
    cx: &mut Cx<'_>,
) -> Result<Option<Without>, InsertError> {
    // perf: issue 4047: for a boss whose box a face meets above the support that is not lifted, one Boolean, and
    // two more where that face bounds air inside the boss
    for r in reached {
        let support = r.boss.support;
        let Some(own) = r.boss.column.as_ref().and_then(|c| c.alone.as_ref()) else {
            continue;
        };
        let refuse = |cause: KeepError| InsertError::Kept {
            face: support,
            cause,
        };
        let at = done.as_ref().map_or(body, |d| &d.body);
        // the boss without its own bores, which may go down past its foot
        let (solid, made, bored) = reading(since, cx, |budget, cx| {
            let walk = &mut Walk::new(budget, cx.stop);
            let mut bores: Vec<(FaceId, Alone)> = Vec::new();
            let mut bored = BTreeSet::new();
            for bore in bores_of(r.boss, kept) {
                walk.steps(1 + bore.faces.len())?;
                let Some(&seed) = bore.faces.first() else {
                    continue;
                };
                let Some(one) = hole(at, seed, |_| false, &BTreeSet::new(), walk)? else {
                    return Err(not_told(support, bore.faces.clone()));
                };
                bored.extend(one.1.faces.iter().copied());
                bores.push(one);
            }
            let of: Vec<(FaceId, &Alone)> = bores.iter().map(|(on, one)| (*on, one)).collect();
            let plain = if of.is_empty() {
                None
            } else {
                Some(alone::without(at, &of, walk, cx)?.0)
            };
            walk.steps(own.faces.len())?;
            let outer = Alone {
                faces: own.faces.difference(&bored).copied().collect(),
                at: own.at,
            };
            let from = plain.as_ref().unwrap_or(at);
            let solid = alone::solid(from, support, (&outer, Of::Matter), walk, cx)?;
            let solid = solid.ok_or_else(|| not_told(support, r.boss.faces.clone()))?;
            Ok((solid.0, solid.1, bored))
        })?;
        let mut air = op(since, &solid, at, BooleanOp::Subtract, cx)
            .map_err(|e| refuse(KeepError::Boolean(e)))?;
        // what a bore of the boss bounds is open at its top
        let open = reading(since, cx, |budget, cx| {
            let mut walk = Walk::new(budget, cx.stop);
            let mut open = BTreeSet::new();
            for f in air.body.faces() {
                walk.step()?;
                for o in air
                    .changes
                    .faces
                    .origins(f.id())
                    .into_iter()
                    .flat_map(|os| os.iter())
                {
                    walk.step()?;
                    if matches!(o, Origin::Operand(from, Entity::Face(x)) if from.raw() == 1 && bored.contains(x))
                    {
                        open.extend(solids(f));
                    }
                }
            }
            Ok(open.into_iter().collect::<Vec<_>>())
        })?;
        if !air
            .body
            .regions()
            .any(|x| x.is_solid() && !open.contains(&x.id()))
        {
            continue;
        }
        if !open.is_empty() {
            air.body = crate::carry_on::without(&air.body, &open, cx)?
                .ok_or_else(|| not_told(support, r.boss.faces.clone()))?;
        }
        let step = op(since, at, &air.body, BooleanOp::Union, cx)
            .map_err(|e| refuse(KeepError::Boolean(e)))?;
        // an edge of the air is gone with it
        for &edge in asks.iter().flat_map(|a| &a.edges) {
            cx.stop.check()?;
            if step.body.edge(edge).is_none() {
                let beside = at.edge(edge).into_iter().flat_map(scx_brep::Edge::fins);
                return Err(refuse(KeepError::SealedCut {
                    edge,
                    cut: beside.map(|x| x.face).collect(),
                }));
            }
        }
        // the air was the boss less the body, so the body's entities came in as its second operand's
        let mut changes = made.then(air.changes, &air.body, |o| o);
        changes.map_operand_origins(|_, e| vec![Origin::of(e).unwrap_or(Origin::Free)]);
        let free = operand_origins(step.changes, |_| vec![Origin::Free]);
        let (whole, mut cuts) = match done {
            Some(d) => (d.changes.then(free, &step.body, |o| o), d.cuts),
            None => (free, Vec::new()),
        };
        cuts.push((
            support,
            Kit {
                body: air.body,
                changes,
            },
        ));
        done = Some(Without {
            body: step.body,
            changes: whole,
            cuts,
        });
    }
    Ok(done)
}

/// `asks` blended on the body `on` without its holes, and those cut again, the last taken first. The
/// features are read afresh there.
///
/// # Errors
///
/// As [`super::blend_kept`].
pub(super) fn blend(
    since: u64,
    body: &Brep,
    asks: &[BlendAsk],
    (on, kept): (Without, &Kept),
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let again = reading(since, cx, |budget, cx| {
        ahead(&on.body, asks, opts.wall_foot, budget, cx)
    })?;
    if again.retried.is_some() {
        cx.scratch.owe(scx_num::cert::Owed::PinRetry, None);
    }
    // the holes that stay on it are watched by the blend of the body without its features
    let again = match again.value.kept {
        Some(k) if kept.feet => k.at_feet(),
        k => k,
    };
    let Some(again) = again else {
        let boss = kept.features.first();
        return Err(not_told(
            boss.map_or(FaceId::from_raw(0), |f| f.support),
            boss.map_or_else(Vec::new, |f| f.faces.clone()),
        ));
    };
    let Blended {
        done,
        mut made,
        mut corners,
        ends: _,
    } = kept_in_steps(since, &on.body, asks, &again, opts, cx)?;
    let mut changes = reading(since, cx, |budget, cx| {
        let mut walk = Walk::new(budget, cx.stop);
        (on.changes).then_by(done.changes, &done.body, |o| o, |n| walk.steps(n))
    })?;
    let mut at = done.body;
    for (face, cut) in on.cuts.iter().rev() {
        // perf: issue 4047: one Boolean for each hole, as drilling it last is
        let step =
            op(since, &at, &cut.body, BooleanOp::Subtract, cx).map_err(|e| InsertError::Kept {
                face: *face,
                cause: KeepError::Boolean(e),
            })?;
        changes = reading(since, cx, |budget, cx| {
            let named = |e: Entity, pay: &mut dyn FnMut(usize) -> Result<(), InsertError>| {
                pay(cut.named(e).map_or(1, |os| os.as_slice().len()))?;
                Ok(cut.stands_for(body, e, |e| live(&at, e)))
            };
            carried_over(
                (changes, &mut made, &mut corners),
                (step.changes, &step.body),
                named,
                &mut Walk::new(budget, cx.stop),
            )
        })?;
        at = step.body;
    }
    let changes = reading(since, cx, |budget, cx| {
        named_again(changes, &at, &mut Walk::new(budget, cx.stop))
    })?;
    within_budget(since, cx)?;
    let report = reported(&at, cx.scratch.charged().saturating_sub(since));
    Ok(Blended::new(Done::new(at, changes, report), made, corners))
}

/// `e` where `at` has it still.
fn live(at: &Brep, e: Entity) -> Origin {
    let here = match e {
        Entity::Face(x) => at.face(x).is_some(),
        Entity::Edge(x) => at.edge(x).is_some(),
        Entity::Vertex(x) => at.vertex(x).is_some(),
        _ => false,
    };
    Origin::of(e).filter(|_| here).unwrap_or(Origin::Free)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_boolean::boolean;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::block;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    use super::super::alone::tests::{Read, at_every_unit, many_sided, prism};
    use super::*;
    use crate::Size;

    /// The slab of [`many_sided`], its post of `n` sides, with a hole of as many sides from below that ends
    /// inside the post, and the slab's bottom.
    fn drilled(n: u32) -> (Brep, FaceId) {
        let (body, _) = many_sided(n);
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let tool = prism(n, 0.8, -5.0, 6.0);
        let cut = boolean(&body, &tool, BooleanOp::Subtract, &mut plain.cx(&doc));
        let body = cut.unwrap().body;
        let low = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().max().z < -3.0;
        let bottom = body.faces().find(low).unwrap().id();
        (body, bottom)
    }

    /// A hole of many sides is found by any of its faces and copied as a solid; the read ends where it is
    /// stopped or spent, and its work grows as the hole does.
    #[test]
    fn a_hole_is_found_by_any_face_and_paid_for() {
        let free = Stop::new();
        let find = |body: &Brep, seed: FaceId, walk: &mut Walk<'_>| {
            hole(body, seed, |_| false, &BTreeSet::new(), walk)
        };
        let mut work = Vec::new();
        for n in [25, 100] {
            let (body, bottom) = drilled(n);
            let mut budget = Budget::unlimited();
            let walk = &mut Walk::new(&mut budget, &free);
            let rim = body.face(bottom).unwrap().loops().nth(1).unwrap();
            let mut beside = rim.uses().next().unwrap().edge().fins();
            let seed = beside.find(|f| f.face != bottom).unwrap().face;
            let (on, found) = find(&body, seed, walk).unwrap().unwrap();
            assert_eq!((on, found.faces.len()), (bottom, n as usize + 1));
            for &other in &found.faces {
                let (at, same) = find(&body, other, walk).unwrap().unwrap();
                assert_eq!((at, &same.faces), (on, &found.faces));
            }
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let made = alone::solid(&body, on, (&found, Of::Air), walk, &plain.cx(&doc));
            assert_eq!(made.unwrap().unwrap().0.faces().count(), n as usize + 2);
            let read: Read<'_> = &|w| find(&body, seed, w).map(drop);
            work.push(at_every_unit(read));
        }
        assert!(2 * work[0] < work[1] && work[1] < 8 * work[0], "{work:?}");
    }

    /// What reaches into a boss under a fill is asked of each face's box, paid for before it is read: with a hole
    /// of 25 and of 100 sides below the boss, the work grows as the faces do.
    #[test]
    fn what_reaches_into_a_boss_is_paid_for() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut work = Vec::new();
        for n in [25, 100] {
            let (body, bottom) = drilled(n);
            let at = Frame::new(Point3::new(0.0, 8.0, -1.0), Vec3::Z, Vec3::X).unwrap();
            let wall = block(&at, [10.0, 2.0, 11.0].map(mm), &mut plain.cx(&doc)).unwrap();
            let step = boolean(&body, &wall.body, BooleanOp::Union, &mut plain.cx(&doc));
            let body = step.unwrap().body;
            let foot = body.edges().find(|e| {
                let on = |v: &scx_brep::Vertex<'_>| v.point().y == 8.0 && v.point().z == 0.0;
                on(&e.start()) && on(&e.end())
            });
            let asks = [BlendAsk {
                edges: vec![foot.unwrap().id()],
                size: Size::Radius(mm(7.0)),
                section: scx_surface::blend::Section::Circle,
            }];
            let cx = &mut plain.cx(&doc);
            let kept = ahead(&body, &asks, crate::WallFoot::Stop, &mut cx.budget(), cx);
            let kept = kept.unwrap().value.kept.unwrap();
            let free = Stop::new();
            let mut budget = Budget::unlimited();
            let found = reached_into(&body, &kept, &mut Walk::new(&mut budget, &free));
            let found = found.unwrap();
            assert_eq!(found.len(), 1);
            // the hole's sides and its end, not the slab's bottom
            assert_eq!(found[0].by.len(), n as usize + 1);
            assert!(!found[0].by.contains(&bottom));
            let read: Read<'_> = &|w| reached_into(&body, &kept, w).map(drop);
            work.push(at_every_unit(read));
        }
        assert!(2 * work[0] < work[1] && work[1] < 8 * work[0], "{work:?}");
    }
}
