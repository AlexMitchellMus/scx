// Written for solidcorex. Apache-2.0.
//! What the edges nobody picked lead to where a blend runs past an opening
//! (tangency-labs/scx#3373).
//!
//! An opening parts every edge it is cut through, not only the picked one. Filling it makes one edge
//! of such pieces and cutting it again parts that one anew, so each piece would lead to all of them,
//! however far they lie from the blend, and the vertices between them to every piece.
//!
//! Which edge of the part an edge of the result comes from is told by where it lies: one that lies on
//! one unpicked edge of the part comes from that edge alone, whole or cut short, and a vertex at a
//! vertex of the part from that vertex alone. Where a seam has a whole circle or ellipse start does
//! not count. What lies on a face of the blend, and on no edge of the part or on two, keeps what the
//! steps said of it.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, EntityChanges, Face, Loop, Origin, Origins, Tracked, VertexId,
};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;

use super::Meter;
use super::lone_piece::{pay_to_compose, rename, resolved};
use crate::insert::{InsertError, MadeFace, NoItems};

/// What each entity of the result lies on, by its id there: one of the same kind of the part.
type From<I> = BTreeMap<I, I>;

/// Where an edge or a vertex lies.
struct Place<'a> {
    /// Points along it, evenly in its parameter, the first and the last its ends.
    along: [Point3; 5],
    curve: Option<(&'a Curve, &'a Extent1d)>,
}

impl<'a> Place<'a> {
    fn of_edge(body: &'a Brep, e: EdgeId) -> Option<Self> {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let [p, q] = edge.ends();
        let [p, q] = [body.vertex(p)?.point(), body.vertex(q)?.point()];
        let [r, s, t] = [0.25, 0.5, 0.75].map(|t| curve.point(interval.evaluate(t)));
        let along = [p, r, s, t, q];
        let curve = Some((curve, interval));
        Some(Self { along, curve })
    }

    fn of_vertex(body: &'a Brep, v: VertexId) -> Option<Self> {
        let along = [body.vertex(v)?.point(); 5];
        Some(Self { along, curve: None })
    }

    fn middle(&self) -> Point3 {
        let [_, _, middle, _, _] = self.along;
        middle
    }

    /// Between which `x` the middle of what lies on it is.
    fn reach(&self) -> [f64; 2] {
        let about = |c: Point3, r: f64| [c.x - r, c.x + r];
        match self.curve.map(|c| c.0) {
            Some(Curve::Line(_)) => {
                let [p, .., q] = self.along;
                [p.x.min(q.x), p.x.max(q.x)]
            }
            Some(Curve::Circle(c)) => about(c.frame().origin(), c.radius().mm()),
            Some(Curve::Ellipse(c)) => {
                about(c.frame().origin(), c.semi_x().mm().max(c.semi_y().mm()))
            }
            _ => about(self.middle(), 0.0),
        }
    }

    /// Whether `other` lies on it to `near`: on its line, circle or ellipse between its ends, else
    /// at the same points from end to end, whichever way each runs.
    fn holds(&self, other: &Self, near: f64) -> bool {
        if let Some((curve, over)) = self.curve
            && matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_))
        {
            return other.along.iter().all(|p| {
                let foot = curve.invert(*p, Some(over));
                foot.is_ok_and(|foot| curve.foot_within(over, *p, foot).distance <= near)
            });
        }
        let close = |(p, q): (&Point3, &Point3)| p.distance(*q) <= near;
        let (a, b) = (&self.along, &other.along);
        a.iter().zip(b).all(close) || a.iter().zip(b.iter().rev()).all(close)
    }
}

/// Has each edge and vertex of the result that lies on one of `body` come from that one alone
/// ([module docs](self)). `picked` are the edges blended and `made` its faces in the result.
/// `false` where the part with a new name for an edge does not finish.
///
/// **Cost.** Every entry of the changes and the rims of the `made` faces, once. Each edge and vertex
/// of the part an entry tells of against those of the result within its reach along `x`. The changes
/// composed again for the splits, and all of it twice where an edge's name stayed on another's piece.
///
/// # Errors
///
/// A spent budget, a stop, and edge ids that have run out.
pub(super) fn give_back(
    done: &mut Done<NoItems>,
    body: &Brep,
    picked: &[EdgeId],
    made: &[MadeFace],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let mut edges = edges_from(done, body, picked, made, m, cx)?;
    let misnamed: Vec<EdgeId> = edges
        .iter()
        .filter(|(now, was)| now != was && body.edge(**now).is_some())
        .map(|(now, _)| *now)
        .collect();
    if !misnamed.is_empty() {
        // perf: PF3373: one more edit of the part and its changes composed again, only where the
        // joined edge's name stayed on another's piece
        if !paid(m, cx, |m, cx| rename(done, &misnamed, &mut m.budget, cx))? {
            return Ok(false);
        }
        edges = edges_from(done, body, picked, made, m, cx)?;
    }
    let vertices = vertices_from(done, body, m, cx)?;
    let (out, changes) = (&done.body, &mut done.changes);
    // a vertex cut into the joined edge names every piece of it: it comes from those it ends
    let told: BTreeSet<EdgeId> = edges.values().copied().collect();
    let mut ends: BTreeSet<(VertexId, EdgeId)> = BTreeSet::new();
    for (now, was) in &edges {
        let at = out.edge(*now).into_iter().flat_map(scx_brep::Edge::ends);
        ends.extend(at.map(|v| (v, *was)));
    }
    for (v, from) in &mut changes.vertices.created {
        let ends_there = |o: &Origin| match o {
            Origin::Edge(e) => !told.contains(e) || ends.contains(&(*v, *e)),
            _ => true,
        };
        let left: Vec<Origin> = from.iter().copied().filter(ends_there).collect();
        if !left.is_empty() && left.len() < from.as_slice().len() {
            *from = Origins::new(left);
        }
    }
    let any = come_from(&mut changes.edges, &edges) | come_from(&mut changes.vertices, &vertices);
    if any {
        paid(m, cx, |m, cx| {
            pay_to_compose((out, changes), &[], &mut m.budget, cx)
        })?;
        // an edit of nothing after it: the splits follow from the origins
        *changes = core::mem::take(changes).then(Changes::default(), out, |o| o);
    }
    Ok(true)
}

/// `f`, which pays from the balance, with what it spent told to the scratch.
fn paid<T>(
    m: &mut Meter,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Meter, &Cx<'_>) -> Result<T, InsertError>,
) -> Result<T, InsertError> {
    let before = m.used();
    let done = f(m, cx);
    cx.scratch.note_charged(m.used().saturating_sub(before));
    done
}

/// The unpicked edges of `body` that edges of the result off the blend's faces `made` lie on.
fn edges_from(
    done: &Done<NoItems>,
    body: &Brep,
    picked: &[EdgeId],
    made: &[MadeFace],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<From<EdgeId>, InsertError> {
    let out = &done.body;
    let (mut was, mut now) = told_of(&done.changes.edges, m, cx)?;
    was.retain(|e| !picked.contains(e));
    let loops = made
        .iter()
        .filter_map(|f| out.face(f.face))
        .flat_map(Face::loops);
    for u in loops.flat_map(Loop::uses) {
        m.charge(1, cx)?;
        now.remove(&u.edge().id());
    }
    let was = was.into_iter();
    let was = was.filter_map(|e| Some((e, Place::of_edge(body, e)?)));
    let now = now.into_iter();
    let now = now.filter_map(|e| Some((e, Place::of_edge(out, e)?)));
    lies_on(body, was.collect(), now.collect(), m, cx)
}

/// The vertices of `body` that vertices of the result stand at. A vertex gets no new name: one whose
/// name stands elsewhere keeps the history it has.
fn vertices_from(
    done: &Done<NoItems>,
    body: &Brep,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<From<VertexId>, InsertError> {
    let (was, now) = told_of(&done.changes.vertices, m, cx)?;
    let was = was.into_iter();
    let was = was.filter_map(|v| Some((v, Place::of_vertex(body, v)?)));
    let now = now.into_iter();
    let now = now.filter_map(|v| Some((v, Place::of_vertex(&done.body, v)?)));
    let mut from = lies_on(body, was.collect(), now.collect(), m, cx)?;
    from.retain(|now, was| now == was || body.vertex(*now).is_none());
    Ok(from)
}

/// The entities of the part that `changes` tells of, and those of the result.
fn told_of<I: Tracked>(
    changes: &EntityChanges<I>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<(BTreeSet<I>, BTreeSet<I>), InsertError> {
    let held = changes
        .created
        .iter()
        .map(|(_, os)| 1 + os.as_slice().len());
    let merged = changes.merged.iter();
    let held = held.chain(merged.map(|g| 1 + g.absorbed.len() + g.taken.len()));
    let held = held.chain(changes.split.iter().map(|s| 1 + s.pieces.len()));
    m.charge(count(held.sum::<usize>() + changes.removed.len()), cx)?;
    let mut was: BTreeSet<I> = changes.removed.iter().copied().collect();
    let mut now: BTreeSet<I> = changes.created.iter().map(|(id, _)| *id).collect();
    for g in &changes.merged {
        was.insert(g.survivor);
        was.extend(&g.absorbed);
        now.insert(g.survivor);
    }
    for s in &changes.split {
        was.insert(s.from);
        now.extend(&s.pieces);
    }
    Ok((was, now))
}

/// Which of `was`, entities of `body`, each of `now` lies on, where it is one.
fn lies_on<I: Tracked>(
    body: &Brep,
    was: Vec<(I, Place<'_>)>,
    mut now: Vec<(I, Place<'_>)>,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<From<I>, InsertError> {
    now.sort_by(|a, b| a.1.middle().x.total_cmp(&b.1.middle().x));
    let mut from = From::new();
    let mut on_two = BTreeSet::new();
    for (id, place) in was {
        let mid = place.middle();
        let span = place.along.iter().map(|p| p.distance(mid));
        let near = resolved(body, mid, 2.0 * span.fold(0.0, f64::max), cx);
        let [low, high] = place.reach();
        let start = now.partition_point(|n| n.1.middle().x < low - near);
        let end = now.partition_point(|n| n.1.middle().x <= high + near);
        let within = now.get(start..end).unwrap_or_default();
        m.charge(1 + count(within.len()), cx)?;
        for (n, _) in within.iter().filter(|n| place.holds(&n.1, near)) {
            if from.insert(*n, id).is_some() {
                on_two.insert(*n);
            }
        }
    }
    from.retain(|now, _| !on_two.contains(now));
    Ok(from)
}

/// Has each entity of the result in `from` come from what it lies on alone; whether that is another
/// history than it had. The splits are left as they were.
fn come_from<I: Tracked>(changes: &mut EntityChanges<I>, from: &From<I>) -> bool {
    let mut any = false;
    for (id, origins) in &mut changes.created {
        if let Some(was) = from.get(id)
            && origins.as_slice() != [was.origin()]
        {
            *origins = Origins::new(vec![was.origin()]);
            any = true;
        }
    }
    // what was merged into one of them was not: its name is gone, and what lies on it, if anything
    // does, names it as an origin
    let mut gone: BTreeSet<I> = changes.removed.iter().copied().collect();
    changes.merged.retain(|g| {
        let apart = from.contains_key(&g.survivor);
        if apart {
            gone.extend(&g.absorbed);
            any = true;
        }
        !apart
    });
    changes.removed = gone.into_iter().collect();
    any
}

fn count(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, TAU};
    use std::sync::Arc;

    use scx_curve::{Circle, Ellipse, Line};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    fn place<'a>(curve: &'a Curve, over: &'a Extent1d) -> Place<'a> {
        Place {
            along: [0.0, 0.25, 0.5, 0.75, 1.0].map(|t| curve.point(over.evaluate(t))),
            curve: Some((curve, over)),
        }
    }

    /// Whether what of `other` lies over `to` lies on `one` over `from`, its middle within the reach.
    fn on(one: &Curve, from: [f64; 2], other: &Curve, to: [f64; 2]) -> bool {
        let [from, to] = [from, to].map(|[a, b]| Extent1d::new(a, b).unwrap());
        let (one, other) = (place(one, &from), place(other, &to));
        let held = one.holds(&other, 1e-9);
        let [low, high] = one.reach();
        assert!(!held || (low - 1e-9..=high + 1e-9).contains(&other.middle().x));
        held
    }

    #[test]
    fn a_place_holds_what_lies_between_its_ends() {
        let tilted = |turn: f64| {
            let (z, x) = (
                Vec3::new(1.0, 2.0, 2.0) / 3.0,
                Vec3::new(2.0, 1.0, -2.0) / 3.0,
            );
            let (s, c) = (fmath::sin(turn), fmath::cos(turn));
            Frame::new(Point3::new(3.0, -4.0, 5.0), z, x * c + z.cross(x) * s).unwrap()
        };
        let mm = Length::from_mm;
        let line = |a: f64, b: f64| {
            let at = |x: f64| Point3::new(x, 2.0 * x, 1.0);
            Curve::Line(Line::new(at(a), at(b) - at(a)).unwrap())
        };
        let circle =
            |turn| Curve::Circle(Circle::new(tilted(turn), mm(5.0), Sense::Forward).unwrap());
        let ellipse =
            |sense| Curve::Ellipse(Ellipse::new(tilted(0.0), mm(7.0), mm(5.0), sense).unwrap());

        // a line, and one that runs the other way
        assert!(on(&line(0.0, 8.0), [0.0, 1.0], &line(8.0, 0.0), [0.0, 1.0]));
        assert!(on(&line(0.0, 8.0), [0.0, 1.0], &line(8.0, 0.0), [0.0, 0.5]));
        assert!(!on(
            &line(0.0, 8.0),
            [0.0, 0.5],
            &line(8.0, 0.0),
            [0.0, 1.0]
        ));
        // an arc, cut short, past its end, and on the circle read from another start
        let arc = [0.0, FRAC_PI_2];
        assert!(on(&circle(0.0), arc, &circle(0.0), [0.2, 1.0]));
        assert!(!on(&circle(0.0), arc, &circle(0.0), [1.0, 2.0]));
        assert!(!on(&circle(0.0), arc, &circle(0.0), [2.0, 3.0]));
        assert!(on(&circle(0.0), arc, &circle(0.3), [0.0, 1.0]));
        // the whole of one, wherever each starts
        for start in [0.0, 1.0, -2.0] {
            let whole = [start, start + TAU];
            assert!(on(&circle(0.0), [0.0, TAU], &circle(0.3), whole));
            assert!(on(&circle(0.0), whole, &circle(0.3), [0.0, TAU]));
            let (one, other) = (ellipse(Sense::Forward), ellipse(Sense::Reversed));
            assert!(on(&one, [0.0, TAU], &other, whole));
            assert!(!on(&circle(0.0), [0.0, TAU], &one, whole));
        }
        // a spline only from end to end
        let bow = |mut at: Vec<[f64; 3]>, back: bool| {
            if back {
                at.reverse();
            }
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, at, None).unwrap()))
        };
        let at = || vec![[0.0, 0.0, 0.0], [4.0, 6.0, 1.0], [9.0, 0.0, 3.0]];
        for back in [false, true] {
            assert!(on(
                &bow(at(), false),
                [0.0, 1.0],
                &bow(at(), back),
                [0.0, 1.0]
            ));
            assert!(!on(
                &bow(at(), false),
                [0.0, 1.0],
                &bow(at(), back),
                [0.0, 0.9]
            ));
        }
    }
}
