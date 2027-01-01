// Written for solidcorex. Apache-2.0.
//! Two edges that run along each other are cut at the same places (`PF13477`).
//!
//! **The case.** A left-hand thread groove cut into a rod that has a right-hand one. Where the rod is a
//! whole number of pitches long, the root edges of the two grooves cross in the plane of the rod's end.
//! Three curves then pass one place: the two root edges and the root's circle in the end. A root edge
//! rises 0.06 for each unit it goes round, so where the three pairs of them meet is `2.4e-5` to `5e-5`
//! apart on the circle, though each curve is within `3e-6` of the others all along there. Stage 3 keeps the
//! three places, as they are farther apart than the coincidence, and finds each on the two curves that
//! meet there. Whether the third passes it within coincidence too, only a corner is asked.
//!
//! **The rule.** Stage 5 makes one edge of two pieces that run along each other ([`Lying::along`]), by the
//! merged points at their ends. So both edges have to be cut at every place where either is, over the
//! stretch they share: the ends of the stretch are places of the edge it runs along, and every place of
//! that edge between them is one of the edge that runs. Such a place is put on the other edge at its foot
//! there, where that is within the two edges' coincidence and farther than that from the edge's own
//! ends. The point holds the distance.
//!
//! **One edge carries a piece.** Where a groove's flank and its root edge leave a corner 0.06 wide, the other
//! groove's root edge runs along both for a while, and its place past the corner is on one of them alone.
//! The piece that ends there is then that edge's ([`carried`]); the other gets no place for it. At a
//! pitch of 1.75 the two are `1.14e-5` apart at that place, each within `1e-5` of the edge between
//! them: as one edge they would take a corner wider than the resolution with them.
//!
//! A stretch that lacks a place could not be matched, and was refused (`BooleanDefect::Piece`), so nothing
//! changes for a body that needs no such place. The faces beside an edge that got one, or lost a piece, are
//! noted ([`FaceFace::helped`]): the steps of stage 5 that go with this rule act in those alone.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_brep::{EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;

use crate::contact::On;
use crate::error::BooleanError;
use crate::faceface::{FaceFace, Lying, held_on};
use crate::geom::{EdgeFoot, Operands, Side, edge_foot, recorded};
use crate::passing_edge::{Walk, at, pay};
use crate::points::Point;

/// The places inside each edge of a set, in order along it, and the pieces of `lying` that name it.
#[derive(Default)]
struct Edges {
    cuts: BTreeMap<(Side, EdgeId), Vec<(f64, usize)>>,
    pieces: BTreeMap<(Side, EdgeId), Vec<usize>>,
}

/// Gives both of two edges that run along each other the merged points of either (module docs), and cuts
/// the lying pieces there.
///
/// perf: a look at each lying piece; where one runs along an edge, one at what each point is on and a second at each
/// piece. Only where a piece lacks a place: a foot a place, and a unit for each piece that names the edge it
/// is put on.
pub(crate) fn shared_cuts(
    ops: Operands<'_>,
    points: &mut [Point],
    ff: &mut FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut walk = Walk::default();
    walk.on(ff.lying.len(), budget, stop)?;
    let mut edges = Edges::default();
    for l in &ff.lying {
        if let Some(e) = l.along {
            edges.cuts.entry((l.side, l.edge)).or_default();
            edges.cuts.entry((l.side.other(), e)).or_default();
        }
    }
    if edges.cuts.is_empty() {
        return Ok(());
    }
    for (i, p) in points.iter().enumerate() {
        walk.on(p.on.iter().map(Vec::len).sum(), budget, stop)?;
        for (side, on) in Side::BOTH.into_iter().zip(&p.on) {
            for o in on {
                if let On::Edge { edge, t } = *o
                    && let Some(cuts) = edges.cuts.get_mut(&(side, edge))
                {
                    cuts.push((t, i));
                }
            }
        }
    }
    // where each place is in its edge's order; `None` for one the edge passes twice
    let mut order: BTreeMap<(Side, EdgeId, usize), Option<usize>> = BTreeMap::new();
    for (&(side, edge), cuts) in &mut edges.cuts {
        walk.on(cuts.len(), budget, stop)?;
        cuts.sort_by(in_order);
        for (k, &(_, i)) in cuts.iter().enumerate() {
            let seen = order.entry((side, edge, i));
            seen.and_modify(|k| *k = None).or_insert(Some(k));
        }
    }
    // a piece between two neighbouring places of the edge it runs along lacks none
    let mut left = VecDeque::new();
    walk.on(ff.lying.len(), budget, stop)?;
    for (k, l) in ff.lying.iter().enumerate() {
        let Some(e) = l.along else { continue };
        let of = |i: usize| order.get(&(l.side.other(), e, i)).copied().flatten();
        let whole = matches!(l.ends.map(of), [Some(a), Some(b)] if a.abs_diff(b) == 1);
        if !whole && !lacking(ops, points, &edges, (l, e), &mut walk, budget, stop)?.is_empty() {
            left.push_back(k);
        }
    }
    if left.is_empty() {
        return Ok(());
    }
    walk.on(ff.lying.len(), budget, stop)?;
    for (k, l) in ff.lying.iter().enumerate() {
        edges.pieces.entry((l.side, l.edge)).or_default().push(k);
        if let Some(e) = l.along {
            let other = (l.side.other(), e);
            edges.pieces.entry(other).or_default().push(k);
        }
    }
    // each place is asked of an edge once
    let mut asked: BTreeSet<(Side, EdgeId, usize)> = BTreeSet::new();
    let (mut gone, mut moved) = (BTreeSet::new(), false);
    while let Some(k) = left.pop_front() {
        walk.on(1, budget, stop)?;
        let Some(&l) = ff.lying.get(k) else { continue };
        let Some(e) = l.along.filter(|_| !gone.contains(&k)) else {
            continue;
        };
        let own = edges.pieces.get(&(l.side, l.edge));
        let own = own.map_or(&[][..], Vec::as_slice);
        if carried(
            ops,
            points,
            (&ff.lying, own),
            (k, e),
            &asked,
            &mut walk,
            budget,
            stop,
        )? {
            gone.insert(k);
            note(
                ops,
                ff,
                [(l.side, l.edge), (l.side.other(), e)],
                budget,
                stop,
            )?;
            continue;
        }
        let mut placed: BTreeMap<(Side, EdgeId), Vec<(f64, usize)>> = BTreeMap::new();
        for (side, edge, i) in lacking(ops, points, &edges, (&l, e), &mut walk, budget, stop)? {
            if !asked.insert((side, edge, i)) {
                continue;
            }
            let pair = [(l.side, l.edge), (l.side.other(), e)];
            let Some(foot) = place(ops, points, pair, (side, edge, i), budget, stop)? else {
                continue;
            };
            if foot.owed.is_some() {
                ff.feet.insert((side, edge));
            }
            put_on(ops, points, (side, edge, i), foot);
            note(ops, ff, pair, budget, stop)?;
            placed.entry((side, edge)).or_default().push((foot.t, i));
        }
        for ((side, edge), mut new) in placed {
            new.sort_by(in_order);
            let cuts = edges.cuts.entry((side, edge)).or_default();
            walk.on(cuts.len() + new.len(), budget, stop)?;
            cuts.extend(&new);
            cuts.sort_by(in_order);
            // every piece of this edge is cut there, and what names it is looked at again
            let named = edges.pieces.get(&(side, edge)).cloned();
            for k in named.into_iter().flatten() {
                pay(1, budget, stop)?;
                left.push_back(k);
                let Some(&whole) = ff.lying.get(k) else {
                    continue;
                };
                if (whole.side, whole.edge) != (side, edge) {
                    continue;
                }
                let mut rest = whole;
                for &(t, i) in within(&new, whole.t.min(), whole.t.max()) {
                    pay(1, budget, stop)?;
                    let Some([first, last]) = cut(&rest, t, i) else {
                        continue;
                    };
                    moved = true;
                    let at = ff.lying.len();
                    ff.lying.push(first);
                    edges.pieces.entry((side, edge)).or_default().push(at);
                    if let Some(e) = first.along {
                        let other = (first.side.other(), e);
                        edges.pieces.entry(other).or_default().push(at);
                        left.push_back(at);
                    }
                    rest = last;
                }
                if let Some(l) = ff.lying.get_mut(k) {
                    *l = rest;
                }
            }
        }
    }
    if !gone.is_empty() {
        walk.on(ff.lying.len(), budget, stop)?;
        let mut k = 0..;
        ff.lying
            .retain(|_| k.next().is_none_or(|k| !gone.contains(&k)));
    }
    if moved {
        // the order stage 4 gives them in
        walk.on(ff.lying.len(), budget, stop)?;
        ff.lying.sort_by(|p, q| {
            (p.side, p.edge, p.face)
                .cmp(&(q.side, q.edge, q.face))
                .then(p.t.min().total_cmp(&q.t.min()))
        });
    }
    Ok(())
}

/// Notes the faces beside two edges that run along each other, where a place or a piece of theirs was changed.
fn note(
    ops: Operands<'_>,
    ff: &mut FaceFace,
    pair: [(Side, EdgeId); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    for (side, edge) in pair {
        pay(1, budget, stop)?;
        let Some(e) = ops.of(side).edge(edge) else {
            continue;
        };
        ff.helped.extend(e.fins().map(|f| (side, f.face)));
    }
    Ok(())
}

/// Places of one edge by parameter, then by point.
fn in_order(a: &(f64, usize), b: &(f64, usize)) -> Ordering {
    a.0.total_cmp(&b.0).then(a.1.cmp(&b.1))
}

/// The places of `cuts`, which are [`in_order`], from `lo` to `hi`.
fn within(cuts: &[(f64, usize)], lo: f64, hi: f64) -> &[(f64, usize)] {
    let from = cuts.partition_point(|&(t, _)| t < lo);
    let to = cuts.partition_point(|&(t, _)| t <= hi);
    cuts.get(from..to).unwrap_or_default()
}

/// Whether the piece `k`, said to run along `e`, ends where `e` has no place, and another edge of that body
/// carries the same piece between the same two places: the piece is that edge's then. A place put on
/// `e` (`asked`) is none that it had.
fn carried(
    ops: Operands<'_>,
    points: &[Point],
    (lying, own): (&[Lying], &[usize]),
    (k, e): (usize, EdgeId),
    asked: &BTreeSet<(Side, EdgeId, usize)>,
    walk: &mut Walk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(l) = lying.get(k) else {
        return Ok(false);
    };
    let other = l.side.other();
    let ends = l.ends.map(|i| points.get(i));
    let listed = |p: Option<&Point>| p.map_or(0, |p| p.on.iter().map(Vec::len).sum::<usize>());
    let long: usize = ends.into_iter().map(listed).sum();
    let holds = |e: EdgeId| {
        l.ends.iter().zip(&ends).all(|(&i, p)| {
            !asked.contains(&(other, e, i)) && p.is_some_and(|p| held_on(ops, p, other, e))
        })
    };
    walk.on(long, budget, stop)?;
    if holds(e) {
        return Ok(false);
    }
    for &m in own {
        walk.on(1, budget, stop)?;
        let Some(x) = lying.get(m).filter(|_| m != k) else {
            continue;
        };
        if x.ends != l.ends && x.ends != [l.ends[1], l.ends[0]] {
            continue;
        }
        // the piece is said of this edge, or as one of the other edge that runs along it
        let by = if (x.side, x.edge) == (l.side, l.edge) {
            x.along
                .filter(|_| x.t.min() < l.t.mid() && l.t.mid() < x.t.max())
        } else {
            same_way_round(ops, l, x).then_some(x.edge)
        };
        if let Some(o) = by.filter(|&o| o != e) {
            walk.on(long, budget, stop)?;
            if holds(o) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether two pieces that run along each other between the same two places are the same way from one to
/// the other, and not the two ways round of a closed edge: their middles are nearer than half the ends
/// are. Of a circle's two ways the middles are a diameter apart.
fn same_way_round(ops: Operands<'_>, a: &Lying, b: &Lying) -> bool {
    let of = |l: &Lying| {
        let EdgeShape::Curve { curve, .. } = ops.of(l.side).edge(l.edge)?.shape() else {
            return None;
        };
        Some([l.t.min(), l.t.mid(), l.t.max()].map(|t| curve.point(t)))
    };
    let (Some([from, one, to]), Some([_, two, _])) = (of(a), of(b)) else {
        return false;
    };
    one.distance(two) < 0.5 * from.distance(to)
}

/// The places one of the piece `l`'s two edges lacks: the piece's own ends, on the edge `e` it runs
/// along, and that edge's places between them, on the piece's.
fn lacking(
    ops: Operands<'_>,
    points: &[Point],
    edges: &Edges,
    (l, e): (&Lying, EdgeId),
    walk: &mut Walk,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Side, EdgeId, usize)>, BooleanError> {
    let other = l.side.other();
    let mut out = Vec::new();
    let mut span = [None; 2];
    for (i, t) in l.ends.into_iter().zip(&mut span) {
        let Some(p) = points.get(i) else { continue };
        walk.on(p.on.iter().map(Vec::len).sum(), budget, stop)?;
        if held_on(ops, p, other, e) {
            *t = at(ops, other, e, p);
        } else {
            out.push((other, e, i));
        }
    }
    // the ends first: what lies between them is read once both are placed
    let [Some(a), Some(b)] = span else {
        return Ok(out);
    };
    let cuts = edges.cuts.get(&(other, e)).map_or(&[][..], Vec::as_slice);
    let between = within(cuts, a.min(b), a.max(b));
    walk.on(between.len(), budget, stop)?;
    for &(_, i) in between {
        if !l.ends.contains(&i)
            && let Some(p) = points.get(i)
        {
            walk.on(p.on.iter().map(Vec::len).sum(), budget, stop)?;
            if !held_on(ops, p, l.side, l.edge) {
                out.push((l.side, l.edge, i));
            }
        }
    }
    Ok(out)
}

/// Where the point `i` is on `side`'s `edge`, one of the two that run along each other (`pair`): its foot
/// within the two's coincidence. `None` where it has none, or the foot is as near one of the edge's ends,
/// or the point is a corner of that side already.
fn place(
    ops: Operands<'_>,
    points: &[Point],
    pair: [(Side, EdgeId); 2],
    (side, edge, i): (Side, EdgeId, usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeFoot>, BooleanError> {
    let [one, two] = pair.map(|(side, e)| ops.of(side).edge(e));
    let (Some(one), Some(two), Some(p), Some(ed)) =
        (one, two, points.get(i), ops.of(side).edge(edge))
    else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(None);
    };
    let [a, b] = &p.on;
    let on = if side == Side::A { a } else { b };
    if on.iter().any(|o| matches!(o, On::Vertex(_))) {
        return Ok(None);
    }
    let reach = ops.coincidence(recorded(one.accuracy()), recorded(two.accuracy()));
    let foot = edge_foot(ed, side, p.at, reach, budget, stop)?.filter(|f| f.distance <= reach);
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    Ok(foot.filter(|f| ends.iter().all(|q| q.distance(f.point) > reach)))
}

/// Puts the point `i` on `side`'s `edge` at `foot`, in place of the faces the edge bounds.
fn put_on(
    ops: Operands<'_>,
    points: &mut [Point],
    (side, edge, i): (Side, EdgeId, usize),
    foot: EdgeFoot,
) {
    let (Some(p), Some(ed)) = (points.get_mut(i), ops.of(side).edge(edge)) else {
        return;
    };
    let [a, b] = &mut p.on;
    let on = if side == Side::A { a } else { b };
    on.retain(|o| !matches!(*o, On::Face { face, .. } if ed.fins().any(|f| f.face == face)));
    on.push(On::Edge { edge, t: foot.t });
    on.sort_by_key(On::key);
    // which edge crosses a face there is said of a side with faces alone
    p.inside.retain(|x| x.side != side);
    p.gap = p.gap.max(foot.distance);
}

/// The two parts of the piece `l` at the point `i` inside it, at `t`; `None` where `t` is not inside.
fn cut(l: &Lying, t: f64, i: usize) -> Option<[Lying; 2]> {
    if !(l.t.min() < t && t < l.t.max()) {
        return None;
    }
    let [from, to] = l.ends;
    Some([
        Lying {
            t: Extent1d::new(l.t.min(), t)?,
            ends: [from, i],
            ..*l
        },
        Lying {
            t: Extent1d::new(t, l.t.max())?,
            ends: [i, to],
            ..*l
        },
    ])
}

#[cfg(test)]
#[path = "shared_cuts_tests.rs"]
mod tests;
