// Written for solidcorex. Apache-2.0.
//! A picked edge on a part a step cut first: every piece the cut left of it (issue 4101).
//!
//! A route that blends beside a wall takes the wall off, blends the picks on what is left and gives the
//! wall back. The solid that takes the wall off is a box, and a side of it may cross a pick: a bore's rim
//! beside the wall, wider across than the box reaches. The Boolean divides the floor along that side and
//! the rim where they meet, then makes the floor one face again. The rim's pieces it leaves apart where
//! one of their faces does not take the joined curve, as on a body held as nets. The pick was found again
//! by its middle alone, so only the piece there was blended, and the others stayed sharp with nothing
//! said.
//!
//! [`joined`] joins the pieces at the vertices the cut put on a pick, so the pick is the one edge it was.
//! [`all_pieces`] takes every piece that is left all the same, and says where one is no longer between the
//! pick's own faces, so that no blend of it there is the one asked for.
//!
//! Only for a step that takes a solid off beside the picks. Where an opening is filled
//! ([`crate::past_opening`]) the history of a pick names the edge's other pieces too, which nobody picked.

use std::collections::BTreeSet;

use scx_bodyq::closest_to_point;
use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Edge, EdgeId};
use scx_num::budget::Budget;
use scx_num::vector3d::Point3;

use crate::carry_on::{stopped, stops};
use crate::insert::InsertError;
use crate::opposite::pay;
use crate::past_opening::edge_middle;

/// `now`, made of `body` by `changes`, with the pieces of each of `picks` joined at the vertices the
/// change put on it, and what that changed; `None` where no pick is in pieces, or none are joined. A
/// pick's own ends stay, a closed one's seam too.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a read of the edges' history; where a pick is in pieces, one of the vertices' too, and the joins
pub(crate) fn joined(
    body: &Brep,
    now: &Brep,
    changes: &Changes,
    picks: &[EdgeId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, InsertError> {
    let edges = changes.edges.kept_index(|n| pay(budget, cx.stop, n))?;
    let mut parted = Vec::new();
    for &e in picks {
        let mut ends = BTreeSet::new();
        let mut pieces = 0_usize;
        for x in edges.of(e) {
            pay(budget, cx.stop, 1)?;
            if let Some(x) = now.edge(x) {
                pieces += 1;
                ends.extend(x.ends());
            }
        }
        if pieces > 1 {
            parted.push((e, ends));
        }
    }
    if parted.is_empty() {
        return Ok(None);
    }
    let vertices = changes.vertices.kept_index(|n| pay(budget, cx.stop, n))?;
    let (mut at, mut own) = (BTreeSet::new(), BTreeSet::new());
    for (e, ends) in parted {
        for v in body.edge(e).into_iter().flat_map(Edge::ends) {
            for v in vertices.of(v) {
                pay(budget, cx.stop, 1)?;
                own.insert(v);
            }
        }
        at.extend(ends);
    }
    at.retain(|v| !own.contains(v));
    if at.is_empty() {
        return Ok(None);
    }
    // (the draft and its finish go over the whole part)
    let whole = now.edges().len() + now.faces().len();
    pay(budget, cx.stop, whole)?;
    let mut draft = now.edit();
    let made = draft.join_edges_among_anew(&at, cx.doc, |n| pay(budget, cx.stop, n))?;
    if made.edges.is_empty() {
        return Ok(None);
    }
    pay(budget, cx.stop, whole)?;
    // (a part that does not finish so is blended in its pieces)
    Ok(draft.finish(cx.doc).ok())
}

/// Whether the piece `x` of `now` lies along the edge `e` of `body` for some way, both on one curve: its
/// middle is on `e`, or an end of `e` is on `x` between its ends. A cut can join a pick to an edge it runs
/// on into and part the two again elsewhere, and a piece past the pick's end is none of the pick's. `None`
/// where that is not read.
///
/// # Errors
///
/// A spent budget or a stop.
fn along(
    (body, e): (&Brep, EdgeId),
    (now, x): (&Brep, EdgeId),
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    let (Some(pick), Some(piece)) = (body.edge(e), now.edge(x)) else {
        return Ok(None);
    };
    let Some(middle) = edge_middle(now, x) else {
        return Ok(None);
    };
    let mut on = |b: &Brep, e: EdgeId, p: Point3| {
        pay(budget, cx.stop, 1)?;
        match closest_to_point(b, &[], &[e], p, budget, cx.stop) {
            Ok(near) => Ok(near.map(|n| n.distance.mm() <= tol)),
            Err(why) if stops(why.kind()) => Err(stopped(why.kind(), cx)),
            Err(_) => Ok(None),
        }
    };
    match on(body, e, middle)? {
        Some(false) => {}
        read => return Ok(read),
    }
    for p in [pick.start().point(), pick.end().point()] {
        let at_an_end = [piece.start(), piece.end()]
            .iter()
            .any(|q| q.point().distance(p) <= tol);
        if at_an_end {
            continue;
        }
        match on(now, x, p)? {
            Some(false) => {}
            read => return Ok(read),
        }
    }
    Ok(Some(false))
}

/// `found`, the edges of `now` found again for each of `picks`, with every other piece `changes` kept of
/// that pick, in the order of their ids; one that lies past the pick's ends ([`along`]) is not of it.
/// `false` where a piece is no longer between the pick's two faces:
/// the blend of the pick is then not all to be had on `now`. Also where a piece is not read.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a read of the edges' history, and where a pick is in pieces of the faces', and up to three
// inversions a piece
pub(crate) fn all_pieces(
    body: &Brep,
    now: &Brep,
    changes: &Changes,
    picks: &[EdgeId],
    found: &mut [Vec<EdgeId>],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let edges = changes.edges.kept_index(|n| pay(budget, cx.stop, n))?;
    let tol = cx.doc.resolution().approx().mm();
    let mut faces = None;
    for (&e, found) in picks.iter().zip(found) {
        let mut others = BTreeSet::new();
        for x in edges.of(e) {
            pay(budget, cx.stop, 1 + found.len())?;
            if now.edge(x).is_some() && !found.contains(&x) {
                others.insert(x);
            }
        }
        if others.is_empty() {
            continue;
        }
        let faces = match &mut faces {
            Some(f) => f,
            none => none.insert(changes.faces.kept_index(|n| pay(budget, cx.stop, n))?),
        };
        let mut sides = Vec::new();
        for f in body.edge(e).into_iter().flat_map(Edge::fins) {
            let mut on = BTreeSet::new();
            for f in faces.of(f.face) {
                pay(budget, cx.stop, 1)?;
                on.insert(f);
            }
            sides.push(on);
        }
        for x in others {
            match along((body, e), (now, x), tol, budget, cx)? {
                Some(true) => {}
                Some(false) => continue,
                None => return Ok(false),
            }
            let mut beside = BTreeSet::new();
            for f in now.edge(x).into_iter().flat_map(Edge::fins) {
                pay(budget, cx.stop, 1)?;
                beside.insert(f.face);
            }
            pay(budget, cx.stop, sides.len())?;
            if sides.iter().any(|on| on.is_disjoint(&beside)) {
                return Ok(false);
            }
            found.push(x);
        }
    }
    Ok(true)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Document, EdgeShape};
    use scx_num::budget::Stop;
    use scx_num::error::ErrorKind;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    use super::*;

    /// A bored block as nets, less a box that stands on its top and ends across the bore, and the bore's
    /// upper rim.
    fn cut_across() -> (Brep, Brep, Changes, EdgeId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let sides = [mm(40.0), mm(40.0), mm(10.0)];
        let base = scx_make::block(&at(-20.0, -20.0, 0.0), sides, cx).unwrap();
        let bore = scx_make::cylinder(&at(0.0, 0.0, -1.0), mm(6.0), mm(12.0), cx).unwrap();
        let bored = boolean(&base.body, &bore.body, BooleanOp::Subtract, cx).unwrap();
        let body = scx_bodyq::nurbs_twin(&bored.body, &[]).unwrap().body;
        let sides = [mm(34.0), mm(60.0), mm(5.0)];
        let tool = scx_make::block(&at(-30.0, -30.0, 10.0), sides, cx).unwrap();
        let less = boolean(&body, &tool.body, BooleanOp::Subtract, cx).unwrap();
        let rim = |e: &Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3].iter().all(|&s| {
                let p = curve.point(interval.evaluate(s));
                ((p.x * p.x + p.y * p.y).sqrt() - 6.0).abs() < 1e-3 && (p.z - 10.0).abs() < 1e-3
            }),
            EdgeShape::Collapsed => false,
        };
        let rim = body.edges().find(rim).unwrap().id();
        (body, less.body, less.changes, rim)
    }

    /// `f` on `grant` units, `halt`: with the stop set.
    fn on<T>(
        grant: u64,
        halt: bool,
        f: impl FnOnce(&mut Budget, &Cx<'_>) -> Result<T, InsertError>,
    ) -> (Result<T, ErrorKind>, u64) {
        let doc = Document::default();
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if halt {
            stop.set();
        }
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = cx.budget();
        let got = f(&mut budget, &cx).map_err(|e| e.kind());
        (got, budget.used())
    }

    /// `f` ends as itself on one unit less than it takes, and at a stop.
    fn is_paid<T>(f: impl Fn(&mut Budget, &Cx<'_>) -> Result<T, InsertError>) {
        let (free, used) = on(u64::MAX, false, &f);
        assert!(free.is_ok() && used > 0);
        assert!(on(used, false, &f).0.is_ok());
        for short in [0, used / 2, used - 1] {
            assert_eq!(on(short, false, &f).0.err(), Some(ErrorKind::Exhausted));
        }
        assert_eq!(on(u64::MAX, true, &f).0.err(), Some(ErrorKind::Cancelled));
    }

    #[test]
    fn the_pieces_of_a_closed_pick_join_at_the_cut_and_keep_its_seam() {
        let (body, now, changes, rim) = cut_across();
        // (the three arcs from the seam to the cut, past it and back)
        assert_eq!(changes.edges.kept(rim).len(), 3);
        let join = |b: &mut Budget, cx: &Cx<'_>| joined(&body, &now, &changes, &[rim], b, cx);
        let (one, joins) = on(u64::MAX, false, join).0.unwrap().unwrap();
        let whole = changes.clone().then(joins, &one, |o| o);
        let kept = whole.edges.kept(rim);
        assert_eq!(kept.len(), 1);
        let place = |b: &Brep, e: EdgeId| {
            let e = b.edge(e).unwrap();
            (e.start().point(), e.end().point())
        };
        let ((a, b), (c, d)) = (place(&body, rim), place(&one, kept[0]));
        assert!(c.distance(a) < 1e-9 && d.distance(b) < 1e-9);
        is_paid(join);
        // a pick no cut has parted is left as it is
        let again = |b: &mut Budget, cx: &Cx<'_>| joined(&body, &one, &whole, &[rim], b, cx);
        assert!(on(u64::MAX, false, again).0.unwrap().is_none());
    }

    #[test]
    fn pieces_not_joined_are_all_taken_or_the_pick_is_not() {
        let (body, now, changes, rim) = cut_across();
        let kept = changes.edges.kept(rim);
        // whichever of them the pick was found by
        for &first in &kept {
            let mut found = [vec![first]];
            let all = on(u64::MAX, false, |b, cx| {
                all_pieces(&body, &now, &changes, &[rim], &mut found, b, cx)
            });
            assert_eq!(all.0, Ok(true));
            let [mut got] = found;
            got.sort_unstable();
            let mut want = kept.clone();
            want.sort_unstable();
            assert_eq!(got, want);
        }
        is_paid(|b, cx| {
            let mut found = [vec![kept[0]]];
            all_pieces(&body, &now, &changes, &[rim], &mut found, b, cx)
        });
        // one of the pick's faces is gone from beside its pieces
        let mut gone = changes.clone();
        let side = body.edge(rim).unwrap().fins().next().unwrap().face;
        gone.faces = scx_brep::EntityChanges::default();
        gone.faces.removed = vec![side];
        let mut found = [vec![kept[0]]];
        let all = on(u64::MAX, false, |b, cx| {
            all_pieces(&body, &now, &gone, &[rim], &mut found, b, cx)
        });
        assert_eq!(all.0, Ok(false));
    }

    /// Two edges of a block's top in one line, parted by a vertex between them, one of them the pick.
    #[test]
    fn a_piece_past_the_picks_end_is_not_of_it() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let at = |x: f64| Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let mm = Length::from_mm;
        let mut top = |x: f64, long: f64| {
            let made = scx_make::block(&at(x), [mm(long), mm(5.0), mm(5.0)], cx).unwrap();
            let on = |e: &Edge<'_>| {
                let ends = [e.start().point(), e.end().point()];
                ends.iter()
                    .all(|p| p.y.abs() < 1e-9 && (p.z - 5.0).abs() < 1e-9)
            };
            let e = made.body.edges().find(on).unwrap().id();
            (made.body, e)
        };
        let pick = top(0.0, 10.0);
        let reads = [
            // within it, all of it, over its end, around it, past its end
            (top(2.0, 3.0), true),
            (top(0.0, 10.0), true),
            (top(8.0, 20.0), true),
            (top(-5.0, 40.0), true),
            (top(10.0, 4.0), false),
        ];
        for ((now, x), want) in reads {
            let read =
                |b: &mut Budget, cx: &Cx<'_>| along((&pick.0, pick.1), (&now, x), 1e-5, b, cx);
            assert_eq!(on(u64::MAX, false, read).0, Ok(Some(want)));
            is_paid(read);
        }
    }
}
