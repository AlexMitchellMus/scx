// Written for solidcorex. Apache-2.0.
//! A picked edge that ends beside a wall and meets another pick, which that wall does not end, at its far end
//! (row `PF13923`).
//!
//! The wall's plane, carried on through the face under the edge, holds the edge's blend ([`crate::side_trim`]).
//! On a slight slope that plane is no deeper under the far end than a blend is high. The picks meet there in a
//! corner, and what the two take together goes on past it, farther than either takes alone: under the plane too,
//! for a corner asks nothing of a wall at the other end of one of its edges.
//!
//! What the edge's blend takes is what the blend of all the picks takes more than the blend of the others. So the
//! part keeps, beside what the blend of all leaves, all behind the wall's plane that the blend of the others alone
//! leaves. Chosen from the part before the blend, by how deep the plane is under the corner. Where the other picks
//! run on into each other there, they take all that goes on past the corner themselves, and only the edge's own
//! blend could reach the plane.
//!
//! A wall that ends every pick at the corner holds them all by [`crate::round_into_wall`]: not read here.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report, carried, settle};
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use crate::carry_on::{self, concave_edge, wedge_read};
use crate::fill_past_rim::frame_square_to;
use crate::flat::Flats;
use crate::insert::{Blended, InsertError, MadeFace, stops_at};
use crate::opening::pay;
use crate::past_opening::{op, prism};
use crate::round_into_wall::{
    GROW, Pick, REACH, Reached, asks_of, backs_of, followed, joined_on, leaving, picks_by,
};
use crate::side_trim::covering;
use crate::straight_on::{noted, reading, within_budget};
use crate::{BlendAsk, BlendOptions};

/// A wall that holds the blend of some of the picks past a corner they make with others.
#[derive(Debug, Clone)]
pub(crate) struct Held {
    /// The pick the wall ends, its face the wall stands on, and the wall's foot there.
    reached: Reached,
    /// A point of the wall's plane, and its unit normal out of the wall's material.
    plane: (Point3, Vec3),
    /// The picks it holds.
    picks: BTreeSet<EdgeId>,
}

impl Held {
    /// That the blend goes into the wall's side.
    const fn refused(&self) -> InsertError {
        InsertError::IntoMaterial {
            edge: self.reached.pick,
            across: self.reached.foot,
            face: self.reached.side,
        }
    }
}

/// The picks, and those at each vertex.
struct Picked {
    each: BTreeMap<EdgeId, Pick>,
    at: BTreeMap<VertexId, Vec<EdgeId>>,
}

fn other_end(body: &Brep, e: EdgeId, v: VertexId) -> Option<VertexId> {
    let [a, b] = body.edge(e)?.ends();
    let far = if a == v { b } else { a };
    (far != v).then_some(far)
}

/// How far from its edge the blend of `p` reaches on either face, and how far under the flat face of outward
/// normal `up`, one of the two, on the other. [`REACH`] sizes where that is not read.
fn reach(
    body: &Brep,
    (p, up): (&Pick, Vec3),
    asks: &[BlendAsk],
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<[f64; 2], InsertError> {
    let outward = |f, budget: &mut Budget| flats.outward(body, f, budget, cx);
    let wedge = wedge_read(body, p.edge, p.reach, outward, budget, cx)?;
    let read = wedge.zip(asks.get(p.ask)).and_then(|(w, ask)| {
        let [a, b] = backs_of(&w, &ask.size)?;
        // (the way into `up`'s own face is square to it)
        let under = |way: Vec3, back: f64| back * (-way.dot(up)).max(0.0);
        Some([a.max(b), under(w.into[0], a).max(under(w.into[1], b))])
    });
    Ok(read.unwrap_or([REACH * p.reach; 2]))
}

impl Picked {
    /// The picks that run on smoothly from `p`, away from its end `v`, and the vertex where the last of them ends.
    fn run_from(
        &self,
        body: &Brep,
        (p, v): (EdgeId, VertexId),
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(BTreeSet<EdgeId>, VertexId)>, InsertError> {
        let Some(mut u) = other_end(body, p, v) else {
            return Ok(None);
        };
        let (mut run, mut last) = (BTreeSet::from([p]), p);
        loop {
            // (where more than one runs on there is no one way: a corner)
            let (mut next, mut more) = (None, false);
            for &o in self.at.get(&u).into_iter().flatten() {
                pay(budget, cx.stop)?;
                if o != last && crate::plan::continues_at(body, last, o, u) {
                    more |= next.replace(o).is_some();
                }
            }
            let Some(o) = next.filter(|_| !more) else {
                return Ok(Some((run, u)));
            };
            let (true, Some(far)) = (run.insert(o), other_end(body, o, u)) else {
                return Ok(None);
            };
            (last, u) = (o, far);
        }
    }

    /// Whether the pick `q` ends, away from `u`, at a face that lies in the plane `(at, out)`.
    fn ends_on(
        &self,
        body: &Brep,
        (q, u): (EdgeId, VertexId),
        (at, out): (Point3, Vec3),
        flats: &mut Flats,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        let Some((_, end)) = self.run_from(body, (q, u), budget, cx)? else {
            return Ok(false);
        };
        let Some(x) = body.vertex(end) else {
            return Ok(false);
        };
        let tol = body.resolution().approx().mm();
        if (x.point() - at).dot(out).abs() > tol {
            return Ok(false);
        }
        let mut read = BTreeSet::new();
        for e in x.edges() {
            pay(budget, cx.stop)?;
            for f in e.fins().map(|f| f.face) {
                if read.insert(f)
                    && let Some(n) = flats.outward(body, f, budget, cx)?
                    && n.dot(out) > 0.0
                    && n.cross(out).length() <= LEVEL
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

/// The sine of the angle up to which two faces at one vertex lie in one plane.
const LEVEL: f64 = 1e-9;

/// The edge of `side` beside `p` at its end `v`, and the face across it.
fn foot_at(
    body: &Brep,
    (side, p, v): (FaceId, EdgeId, VertexId),
    flats: &mut Flats,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(EdgeId, FaceId)>, InsertError> {
    let Some(beside) = flats.loops.of(body, side, budget, cx.stop)?.beside(p) else {
        return Ok(None);
    };
    let at = |g: &EdgeId| *g != p && body.edge(*g).is_some_and(|g| g.ends().contains(&v));
    let Some(g) = beside.into_iter().find(at) else {
        return Ok(None);
    };
    let fins = body.edge(g).into_iter().flat_map(scx_brep::Edge::fins);
    let mut others = fins.map(|f| f.face).filter(|&w| w != side);
    Ok(others.next().map(|w| (g, w)))
}

/// The walls that hold the blend of picks of `asks` past a corner those make with picks the wall does not end.
/// Flat walls and faces, and straight edges of convex blends of one size along them ([`covering`]).
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
// perf: PF13923: on two picks or more, a walk round the faces beside those that meet another at a corner, each
// once, and the normals of the faces at their other ends; where a slope is that near under the corner, a second
// blend, without the picks it holds, a prism and two Booleans
pub(crate) fn held(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Held>, InsertError> {
    let mut found: Vec<Held> = Vec::new();
    if asks.iter().map(|a| a.edges.len()).sum::<usize>() < 2 || !opts.edge_turns.is_empty() {
        return Ok(found);
    }
    let Some(each) = picks_by(asks, |_| pay(budget, cx.stop))? else {
        return Ok(found);
    };
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for p in &each {
        pay(budget, cx.stop)?;
        for v in body.edge(p.edge).into_iter().flat_map(scx_brep::Edge::ends) {
            at.entry(v).or_default().push(p.edge);
        }
    }
    let picked = Picked {
        each: each.iter().map(|p| (p.edge, *p)).collect(),
        at,
    };
    let mut flats = Flats::default();
    for p in &each {
        let Some(edge) = body.edge(p.edge) else {
            continue;
        };
        for v in edge.ends() {
            pay(budget, cx.stop)?;
            // another pick at the far end, before anything of the wall is read
            let met = other_end(body, p.edge, v).and_then(|u| picked.at.get(&u));
            if met.is_none_or(|on| on.len() < 2) {
                continue;
            }
            for side in edge.fins().map(|f| f.face) {
                let on = (side, p.edge, v);
                let Some((foot, wall)) = foot_at(body, on, &mut flats, budget, cx)? else {
                    continue;
                };
                if picked.each.contains_key(&foot) {
                    continue;
                }
                let (Some(up), Some(out)) = (
                    flats.outward(body, side, budget, cx)?,
                    flats.outward(body, wall, budget, cx)?,
                ) else {
                    continue;
                };
                // (a wall upright on the face, or leaning over it, goes down from its foot, or away)
                let level = out.dot(up);
                if level <= 0.0 {
                    continue;
                }
                let Some((run, corner)) = picked.run_from(body, (p.edge, v), budget, cx)? else {
                    continue;
                };
                let (Some(from), Some(to)) = (edge_end(body, v), edge_end(body, corner)) else {
                    continue;
                };
                // the picks at the corner, and how far their blends reach there
                let (mut others, mut far, mut nearer) = (Vec::new(), 0.0_f64, false);
                let mut own = 0.0_f64;
                for &q in picked.at.get(&corner).into_iter().flatten() {
                    let Some(pick) = picked.each.get(&q) else {
                        continue;
                    };
                    let [by, under] = reach(body, (pick, up), asks, &mut flats, budget, cx)?;
                    far = far.max(by);
                    if run.contains(&q) {
                        own = own.max(under);
                    } else {
                        // past the corner its blend goes on the other way
                        nearer |= leaving(body, q, corner).is_some_and(|d| d.dot(out) > 0.0);
                        others.push(q);
                    }
                }
                if others.is_empty() {
                    continue;
                }
                // how deep the plane is under the face at the corner, less what it rises within the blends'
                // reach, against how deep they go; both times the cosine between the two
                let deep = (to - from).dot(out) - far * out.cross(up).length();
                // others that run on into each other there take all that goes on past the corner without the edge
                // too: then it is the edge's own blend alone
                let mut through = others.len() > 1;
                for &q in &others {
                    let mut on = false;
                    for &o in &others {
                        pay(budget, cx.stop)?;
                        on |= o != q && crate::plan::continues_at(body, q, o, corner);
                    }
                    through &= on;
                }
                let high = match (through, nearer) {
                    (true, _) => own,
                    (false, true) => GROW * far,
                    (false, false) => far,
                };
                if deep >= high * level {
                    continue;
                }
                let mut picks = run;
                let mut held_all = true;
                for q in others {
                    if picked.ends_on(body, (q, corner), (from, out), &mut flats, budget, cx)? {
                        picks.insert(q);
                    } else if concave_edge(body, q, far, budget, cx)? == Some(false) {
                        held_all = false;
                    }
                }
                crate::flat::pay(found.len() as u64, budget, cx.stop)?;
                if held_all
                    || found
                        .iter()
                        .any(|h| h.reached.foot == foot && h.picks == picks)
                {
                    continue;
                }
                // (`covering` walks the face round)
                for _ in body.face(side).into_iter().flat_map(scx_brep::Face::uses) {
                    pay(budget, cx.stop)?;
                }
                let Some(ask) = asks.get(p.ask) else {
                    continue;
                };
                let walls = covering(body, ask, p.edge, v, budget, cx)?;
                let wall = walls.into_iter().find(|w| w.reached.side == side);
                // (past where a wall ends beside the edge its plane holds the blend only of an end asked to stop)
                if let Some(wall) = wall.filter(|w| !w.short || stops_at(opts, (p.edge, v))) {
                    found.push(Held {
                        reached: wall.reached,
                        plane: (from, out),
                        picks,
                    });
                }
            }
        }
    }
    Ok(found)
}

fn edge_end(body: &Brep, v: VertexId) -> Option<Point3> {
    body.vertex(v).map(scx_brep::Vertex::point)
}

/// All behind the plane `(at, out)` that `body` reaches: a block with one side in it.
fn behind(
    body: &Brep,
    (at, out): (Point3, Vec3),
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let (Some(frame), Some(all)) = (frame_square_to(at, -out), body.bounding_box()) else {
        return Ok(None);
    };
    let corners = all.corners();
    let far = corners
        .iter()
        .map(|c| (*c - at).length())
        .fold(0.0, f64::max);
    let w = 2.0 * far;
    let c = [(-w, -w), (w, -w), (w, w), (-w, w)].map(|(x, y)| Point2::new(x, y));
    let square = vec![
        Segment::line(c[0], c[1]),
        Segment::line(c[1], c[2]),
        Segment::line(c[2], c[3]),
        Segment::line(c[3], c[0]),
    ];
    prism(&frame, square, Vec::new(), [0.0, w], cx)
}

/// The blend of `asks`, which `all` builds as if no wall held it past the corner, with what each of `walls` holds.
///
/// # Errors
///
/// What `all` refuses; [`InsertError::IntoMaterial`] where the blend of the others alone, or a Boolean after it,
/// gives nothing, for what `all` builds takes of the wall's side; a spent budget, a stop or a defect.
pub(crate) fn blend(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    walls: &[Held],
    cx: &mut Cx<'_>,
    all: impl FnOnce(&mut Cx<'_>) -> Result<Blended, InsertError>,
) -> Result<Blended, InsertError> {
    let Some(given) = walls.first() else {
        return all(cx);
    };
    let since = cx.scratch.charged();
    let mark = cx.scratch.owed_mark();
    let first = noted(since, cx, all, |m| m.done.report.work)?;
    let mut out = first.done.body;
    let mut passes = crate::made_corner::Passes::default();
    passes.end(
        first.done.changes,
        first.made,
        first.corners,
        Vec::new(),
        &out,
    );
    let warnings = first.done.report.warnings.into_iter();
    let (mut said, mut of_body): (Vec<_>, Vec<_>) =
        warnings.partition(|w| crate::split_back::gone(&out, w.entity));
    for wall in walls {
        let refused = wall.refused();
        let on: Vec<EdgeId> = wall.picks.iter().copied().collect();
        let Some((rest, mut alone)) = asks_of(body, asks, opts, &on, false) else {
            return Err(refused);
        };
        alone.end_at.retain(|e| !wall.picks.contains(&e.edge));
        alone.old_ends.retain(|(e, _)| !wall.picks.contains(e));
        alone
            .edge_extensions
            .retain(|e| !wall.picks.contains(&e.edge));
        let made = noted(
            since,
            cx,
            |cx| crate::insert::blend_given(body, &rest, &alone, cx),
            |m| m.done.report.work,
        );
        let others = match made {
            Ok(made) => made,
            Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => {
                return Err(refused);
            }
            Err(e) => return Err(e),
        };
        let step = |a: &Brep, b: &Brep, how, cx: &mut Cx<'_>| {
            let report = |d: &Option<Done<_>>| d.as_ref().map_or(0, |d| d.report.work);
            noted(since, cx, |cx| op(a, b, how, cx), report)
        };
        let Some(block) = noted(since, cx, |cx| behind(body, wall.plane, cx), |_| 0)? else {
            return Err(refused);
        };
        let Some(kept) = step(&others.done.body, &block, BooleanOp::Intersect, cx)? else {
            return Err(refused);
        };
        let on_kept = followed(&others.made, &kept.changes, &kept.body);
        let Some(joined) = step(&out, &kept.body, BooleanOp::Union, cx)? else {
            return Err(refused);
        };
        of_body = carried(&of_body, None, &joined.changes, &joined.body);
        passes.cut(&joined.changes, &joined.body);
        let mut more: Vec<MadeFace> = Vec::new();
        reading(since, cx, |budget, cx| {
            let mut named = BTreeSet::new();
            for m in passes.made() {
                pay(budget, cx.stop)?;
                named.insert(m.face);
            }
            for m in joined_on(&on_kept, &joined.changes, &joined.body) {
                pay(budget, cx.stop)?;
                if named.insert(m.face) {
                    let ask = asks.iter().position(|a| a.edges.contains(&m.edge));
                    more.push(MadeFace {
                        ask: ask.unwrap_or(m.ask),
                        ..m
                    });
                }
            }
            Ok::<(), InsertError>(())
        })?;
        out = joined.body;
        passes.end(joined.changes, more, Vec::new(), Vec::new(), &out);
    }
    let (Some(changes), made, corners) = passes.into_parts() else {
        return Err(given.refused());
    };
    let changes = carry_on::own(changes, &made);
    said.append(&mut of_body);
    said.extend(settle(&mut out, cx.scratch, mark));
    said.sort();
    said.dedup();
    within_budget(since, cx)?;
    let work = cx.scratch.charged().saturating_sub(since);
    let report = Report::new(said, Vec::new(), Vec::new(), work);
    Ok(Blended::new(Done::new(out, changes, report), made, corners))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document, EdgeId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::{Held, held};
    use crate::round_into_wall::tests::dented;
    use crate::{BlendAsk, BlendOptions, InsertError, Size};

    fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        f(&mut Cx::new(
            &doc,
            &settings,
            &mut Scratch::new(),
            &stop,
            &NoTrace,
        ))
    }

    fn block(at: [f64; 3], [z, x]: [Vec3; 2], size: [f64; 3]) -> Brep {
        let frame = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
        with(|cx| scx_make::block(&frame, size.map(Length::from_mm), cx))
            .unwrap()
            .body
    }

    fn joined(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
        with(|cx| boolean(a, b, how, cx)).unwrap().body
    }

    /// A block whose top falls by 1 in `run` right of x = 66, a slanted face beside the slope, an upright block on
    /// the slanted face's back edge; its top edge and that back edge.
    fn slanted(run: f64) -> (Brep, [EdgeId; 2]) {
        let t = 1.0 / run;
        let (up, down) = (Vec3::Z, Vec3::new(0.0, 1.0, -t));
        let over = |n: Vec3, at: [f64; 3]| block(at, [n, down], [900.0, 900.0, 60.0]);
        let slope = over(Vec3::new(0.0, t, 1.0), [500.0, -192.0, 18.0 + 200.0 * t]);
        let slant = Vec3::new(34.0 * t, 24.0 * t, 24.0);
        let slant = over(slant, [306.0, -532.0, 18.0 + 200.0 * t]);
        let off = joined(&slope, &slant, BooleanOp::Intersect);
        let whole = block([0.0; 3], [up, Vec3::X], [96.0, 36.0, 18.0]);
        let part = joined(&whole, &off, BooleanOp::Subtract);
        let post = block([60.0, 30.0, 0.0], [up, Vec3::X], [36.0, 6.0, 30.0]);
        let part = joined(&part, &post, BooleanOp::Union);
        // the corner where the two edges meet, and each one's other end
        let corner = Point3::new(66.0 - 28.0 * 24.0 / 34.0, 36.0, 18.0);
        let edge = |x: f64, y: f64| {
            let near = |p: Point3, x: f64, y: f64| Vec3::new(p.x - x, p.y - y, 0.0).length() < 1e-6;
            let on = |e: &scx_brep::Edge<'_>| {
                let [a, b] = [e.start().point(), e.end().point()];
                [(a, b), (b, a)]
                    .iter()
                    .any(|&(a, b)| (a - corner).length() < 1e-6 && near(b, x, y))
            };
            part.edges().find(on).unwrap().id()
        };
        let edges = [edge(66.0, 8.0), edge(60.0, 36.0)];
        (part, edges)
    }

    fn rounds(edges: &[EdgeId], r: f64) -> Vec<BlendAsk> {
        vec![BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(r)),
            section: scx_surface::blend::Section::Circle,
        }]
    }

    fn read(
        (body, asks): (&Brep, &[BlendAsk]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Held>, InsertError> {
        let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
        let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        held(body, asks, &BlendOptions::default(), budget, &cx)
    }

    /// The slope holds the top edge's blend where its plane is less deep under the corner than the round is high,
    /// whichever edge is picked first; on a steeper slope, or with the top edge alone, nothing is held.
    #[test]
    fn a_slope_near_under_the_corner_holds_the_edge_it_ends() {
        for (run, r, holds) in [(57.3, 2.0, true), (57.3, 0.3, false), (8.0, 2.0, false)] {
            let (body, [top, back]) = slanted(run);
            for picks in [[top, back], [back, top]] {
                let asks = rounds(&picks, r);
                let got = read((&body, &asks), &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert_eq!(got.len(), usize::from(holds), "{run} {r}");
                assert!(got.iter().all(|h| h.picks.iter().eq([&top])));
            }
            let asks = rounds(&[top], r);
            let got = read((&body, &asks), &mut Budget::unlimited(), &Stop::new());
            assert!(got.unwrap().is_empty());
        }
    }

    /// Every grant short of what the reading spends is out of it, the exact one passes, and a stop is a stop.
    #[test]
    fn the_reading_is_paid_for() {
        let (body, picks) = slanted(57.3);
        let asks = rounds(&picks, 2.0);
        let mut whole = Budget::unlimited();
        assert_eq!(
            read((&body, &asks), &mut whole, &Stop::new())
                .unwrap()
                .len(),
            1
        );
        for grant in 0..whole.used() {
            let short = read((&body, &asks), &mut Budget::new(grant), &Stop::new());
            assert!(
                matches!(short, Err(InsertError::Exhausted(_) | InsertError::Plan(_))),
                "{grant} of {}: {short:?}",
                whole.used()
            );
        }
        let exact = read((&body, &asks), &mut Budget::new(whole.used()), &Stop::new());
        assert_eq!(exact.unwrap().len(), 1);
        let stop = Stop::new();
        stop.set();
        let stopped = read((&body, &asks), &mut Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }

    /// Picks all round one face with a dent in each length of it: four times the lengths, four times the work.
    #[test]
    fn the_work_grows_with_the_picks() {
        let used = [8, 32].map(|n| {
            let (body, _, edges) = dented(n);
            let mut budget = Budget::unlimited();
            let asks = rounds(&edges, 0.1);
            let found = read((&body, &asks), &mut budget, &Stop::new());
            assert!(found.unwrap().is_empty());
            budget.used()
        });
        assert!(used[1] <= 4 * used[0], "{used:?}");
    }
}
