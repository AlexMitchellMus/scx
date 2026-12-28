// Written for solidcorex. Apache-2.0.
//! The loops of a face that a round's rails cross off and come back to
//! ([`Insert::reloop`](super::Insert::reloop)), joined end to end by their vertices.
//!
//! A closed face uses its seam once from each side, so two uses start at each of the seam's
//! vertices, a torus's four at its one, and a sphere's pole has the use of no length beside the
//! seam's two. A vertex alone does not say which goes on there. The stored loops do: a use that
//! followed another there and still starts where that one ends goes on from it, and no other use
//! or rail may. So the loops fall into *runs* first, cut only where a use is gone. A run's end is
//! an end the round made, or the end of the use that went.
//!
//! The runs and the rails are then joined at their open ends. Where exactly one of them can go on
//! from an end the join is forced. Where two could (a rail that ends on the seam's own vertex,
//! two notches that touch), the vertices do not say which side each lies on, and none is taken.
//!
//! At a vertex the caller *carried* a seam to, across a rail, three ends meet and which goes on is
//! known: the loop comes along one part of the rail, goes out along the seam's run and back, and on
//! along the rail's other part.

use std::collections::BTreeMap;

use scx_brep::{EdgeUse, FaceRecord, LoopRecord, UvSide, VertexId};
use scx_num::budget::{Budget, Stop};

use super::{FacePiece, InsertError, spend, turned_uses};

/// A use a stored loop still has, with the vertices it runs from and to; `None` where the use
/// is gone.
pub(super) type Held = Option<(EdgeUse, [VertexId; 2])>;

/// Uses that follow each other, each with its number in the stored loops (`usize::MAX` for a
/// rail's).
struct Run {
    uses: Vec<(usize, EdgeUse)>,
    ends: [VertexId; 2],
}

/// The loops that what is left of the `stored` ones makes with the rails' `pieces`, in the order
/// of the first use each has of the stored loops, and starting there. `None` where an end has
/// nothing, or more than one thing, to go on to, or a piece is left over. At each vertex of
/// `carried` the one stored run that starts and ends there goes between the two pieces that end
/// there.
///
/// The work is one unit for each stored use, each piece and each join.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(super) fn chained(
    stored: Vec<Vec<Held>>,
    pieces: Vec<FacePiece>,
    carried: &[VertexId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Vec<EdgeUse>>>, InsertError> {
    let mut loops: Vec<Vec<(usize, EdgeUse)>> = Vec::new();
    let mut runs: Vec<Run> = Vec::new();
    let mut number = 0;
    for mut uses in stored {
        // whether each use goes on from the one before it in the loop
        let ends: Vec<Option<[VertexId; 2]>> =
            uses.iter().map(|u| u.as_ref().map(|u| u.1)).collect();
        let before = ends.iter().cycle().skip(ends.len().saturating_sub(1));
        let mut goes_on: Vec<bool> = ends
            .iter()
            .zip(before)
            .map(|(e, b)| matches!((b, e), (Some(b), Some(e)) if b[1] == e[0]))
            .collect();
        let cut = goes_on.iter().position(|on| !on);
        // each use's number, then the loop from its first cut on
        let mut numbers: Vec<usize> = (number..number + uses.len()).collect();
        number += uses.len();
        let from = cut.unwrap_or(0);
        uses.rotate_left(from);
        goes_on.rotate_left(from);
        numbers.rotate_left(from);
        let whole = cut.is_none();
        let mut open: Option<Run> = None;
        for ((held, on), n) in uses.into_iter().zip(goes_on).zip(numbers) {
            spend(budget, stop)?;
            let Some((u, ends)) = held else {
                runs.extend(open.take());
                continue;
            };
            match &mut open {
                Some(run) if on => {
                    run.uses.push((n, u));
                    run.ends[1] = ends[1];
                }
                _ => runs.extend(open.replace(Run {
                    uses: vec![(n, u)],
                    ends,
                })),
            }
        }
        match open {
            Some(run) if whole => loops.push(run.uses),
            open => runs.extend(open),
        }
    }
    let stored = runs.len();
    for (uses, ends) in pieces {
        spend(budget, stop)?;
        runs.push(Run {
            uses: uses.into_iter().map(|u| (usize::MAX, u)).collect(),
            ends,
        });
    }
    // what may be gone on to from each vertex: a run from its start, a rail from either end
    let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (i, run) in runs.iter().enumerate() {
        at.entry(run.ends[0]).or_default().push(i);
        if i >= stored {
            at.entry(run.ends[1]).or_default().push(i);
        }
    }
    let mut runs: Vec<Option<Run>> = runs.into_iter().map(Some).collect();
    // a run out along a carried seam and back is gone on to from its rail, never begun with
    let seamed = |run: &Run| run.ends[0] == run.ends[1] && carried.contains(&run.ends[0]);
    for first in 0..stored {
        let Some(run) = (runs.get_mut(first)).and_then(|r| r.take_if(|r| !seamed(r))) else {
            continue;
        };
        let (mut lp, mut end, mut last) = (run.uses, run.ends[1], first);
        loop {
            spend(budget, stop)?;
            // each end is come to once at most, so its list is read once; a rail stands in the
            // list of the end it came to as well. A carried seam's vertex is come to twice, by a
            // rail and by the seam's run
            let on = if carried.contains(&end) {
                let from_rail = last >= stored;
                let list = at.get(&end).map_or(&[][..], Vec::as_slice);
                let goes = |i: &&usize| {
                    (**i < stored) == from_rail && runs.get(**i).is_some_and(Option::is_some)
                };
                list.iter().filter(goes).copied().collect()
            } else {
                let mut on = at.remove(&end).unwrap_or_default();
                if last >= stored {
                    on.retain(|&i| i != last);
                }
                on
            };
            let &[next] = on.as_slice() else {
                return Ok(None);
            };
            if next == first {
                break;
            }
            let Some(mut run) = runs.get_mut(next).and_then(Option::take) else {
                return Ok(None);
            };
            if run.ends[0] != end {
                let mut uses: Vec<EdgeUse> = run.uses.into_iter().map(|u| u.1).collect();
                turned_uses(&mut uses);
                run.uses = uses.into_iter().map(|u| (usize::MAX, u)).collect();
                run.ends.reverse();
            }
            (end, last) = (run.ends[1], next);
            lp.extend(run.uses);
        }
        loops.push(lp);
    }
    if runs.iter().any(Option::is_some) {
        return Ok(None);
    }
    for lp in &mut loops {
        let first = lp
            .iter()
            .enumerate()
            .min_by_key(|(_, u)| u.0)
            .map_or(0, |(k, _)| k);
        lp.rotate_left(first);
    }
    loops.sort_by_key(|lp| lp.first().map(|u| u.0));
    let bare = |lp: Vec<(usize, EdgeUse)>| lp.into_iter().map(|u| u.1).collect();
    Ok(Some(loops.into_iter().map(bare).collect()))
}

/// The faces the `loops` bound on `rec`'s surface: each outer loop, in the order given, with the
/// openings that lie inside it after it. `None` where a loop's turn does not show, or where an
/// opening is not proved inside exactly one outer loop and outside every other (one the round took
/// with the strip under it is inside none).
///
/// An opening is placed by the start of its first curve. That its other points lie on the same side
/// is the caller's premise: a rail that crosses an opening's edge is cut there when it is traced.
///
/// The work is one unit for each use of a loop read, once for its turn, and again for each outer
/// loop an opening is asked of.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(super) fn parted(
    loops: Vec<LoopRecord>,
    rec: &FaceRecord,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Vec<LoopRecord>>>, InsertError> {
    let mut outer: Vec<(FaceRecord, Vec<LoopRecord>)> = Vec::new();
    let mut openings: Vec<LoopRecord> = Vec::new();
    for lp in loops {
        for _ in &lp.uses {
            spend(budget, stop)?;
        }
        match lp.is_outer(&rec.surface) {
            Some(true) => {
                let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
                outer.push((alone, vec![lp]));
            }
            Some(false) => openings.push(lp),
            None => return Ok(None),
        }
    }
    for lp in openings {
        let Some([at, _]) = lp.uses.iter().find_map(super::uv_ends) else {
            return Ok(None);
        };
        let mut inside: Option<usize> = None;
        for (k, (alone, _)) in outer.iter().enumerate() {
            for _ in alone.loops.iter().flat_map(|l| &l.uses) {
                spend(budget, stop)?;
            }
            match alone.contains_uv(at) {
                Some(UvSide::Inside) if inside.is_none() => inside = Some(k),
                Some(UvSide::Outside) => {}
                Some(UvSide::Inside | UvSide::Near) | None => return Ok(None),
            }
        }
        let Some((_, held)) = inside.and_then(|k| outer.get_mut(k)) else {
            return Ok(None);
        };
        held.push(lp);
    }
    Ok(Some(outer.into_iter().map(|(_, held)| held).collect()))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeId, UseGeom};
    use scx_curve::{Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_surface::Cylinder;

    use super::*;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The loops of the first face of `b` on a surface with a seam, less the uses `gone` says,
    /// by loop and place.
    fn held(b: &Brep, gone: impl Fn(usize, usize) -> bool) -> Vec<Vec<Held>> {
        let twice = |f: &scx_brep::Face<'_>| {
            let uses: Vec<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
            uses.iter()
                .any(|e| uses.iter().filter(|x| *x == e).count() == 2)
        };
        let face = b.faces().find(twice).unwrap();
        let loops = &face.record().loops;
        let of = |i: usize, k: usize, u: &EdgeUse| {
            let [a, z] = b.edge(u.edge).unwrap().ends();
            let ends = if u.sense == Sense::Forward {
                [a, z]
            } else {
                [z, a]
            };
            (!gone(i, k)).then(|| (u.clone(), ends))
        };
        loops
            .iter()
            .enumerate()
            .map(|(i, l)| {
                l.uses
                    .iter()
                    .enumerate()
                    .map(|(k, u)| of(i, k, u))
                    .collect()
            })
            .collect()
    }

    fn named(loops: &[Vec<EdgeUse>]) -> Vec<Vec<(EdgeId, Sense)>> {
        loops
            .iter()
            .map(|l| l.iter().map(|u| (u.edge, u.sense)).collect())
            .collect()
    }

    fn free(stored: Vec<Vec<Held>>) -> Option<Vec<Vec<EdgeUse>>> {
        chained(
            stored,
            Vec::new(),
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    fn closed_bodies() -> [Brep; 3] {
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let cx = &mut plain.cx(&doc);
        let cylinder = scx_make::cylinder(&Frame::WORLD, mm(5.0), mm(8.0), cx).unwrap();
        let sphere = scx_make::sphere(&Frame::WORLD, mm(5.0), cx).unwrap();
        let torus = scx_make::torus(&Frame::WORLD, mm(9.0), mm(2.0), cx).unwrap();
        [cylinder.body, sphere.body, torus.body]
    }

    /// A seam's vertices, a pole's use of no length and a torus's one vertex, at which four uses
    /// start: a loop nothing left comes back as it was stored.
    #[test]
    fn a_loop_nothing_left_stays_as_it_was() {
        for b in closed_bodies() {
            let stored = held(&b, |_, _| false);
            let want: Vec<Vec<EdgeUse>> = stored
                .iter()
                .map(|l| l.iter().flatten().map(|u| u.0.clone()).collect())
                .collect();
            assert_eq!(named(&free(stored).unwrap()), named(&want));
        }
    }

    /// The torus's loop without two of its four uses: both that are left start and end at the
    /// one vertex, and nothing says how they were to be joined.
    #[test]
    fn two_ways_on_from_one_vertex_are_not_told_apart() {
        let [_, _, torus] = closed_bodies();
        assert_eq!(held(&torus, |_, _| false)[0].len(), 4);
        assert!(free(held(&torus, |_, k| k % 2 == 1)).is_none());
        // one use gone: the other three are one run, back at its start
        let one = free(held(&torus, |_, k| k == 1)).unwrap();
        assert_eq!(one.iter().map(Vec::len).collect::<Vec<_>>(), [3]);
    }

    /// A rail closes the loop a use left, from either of its ends; two rails between the same
    /// two vertices do not say which of them goes there.
    #[test]
    fn a_rail_goes_in_from_either_end_and_only_alone() {
        let [cylinder, _, _] = closed_bodies();
        let whole = held(&cylinder, |_, _| false);
        // a use that runs from one vertex to another: the seam's
        let k = whole[0]
            .iter()
            .position(|u| u.as_ref().is_some_and(|u| u.1[0] != u.1[1]))
            .unwrap();
        let (seam, ends) = whole[0][k].clone().unwrap();
        let mut back = vec![seam.clone()];
        turned_uses(&mut back);
        let ways = [(vec![seam], ends), (back, [ends[1], ends[0]])];
        let want: Vec<EdgeUse> = whole[0].iter().flatten().map(|u| u.0.clone()).collect();
        for way in ways.clone() {
            let stored = held(&cylinder, |_, at| at == k);
            let got = chained(
                stored,
                vec![way],
                &[],
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert_eq!(
                named(&got.unwrap().unwrap()),
                named(core::slice::from_ref(&want))
            );
        }
        let stored = held(&cylinder, |_, at| at == k);
        let two = chained(
            stored,
            ways.to_vec(),
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(two.unwrap().is_none());
    }

    /// Every use, rail and join is paid for, and the work ends where it is stopped.
    #[test]
    fn the_joins_are_paid_for() {
        let [_, _, torus] = closed_bodies();
        let ask = |units: u64| {
            let mut budget = Budget::new(units);
            let stored = held(&torus, |_, k| k == 1);
            let got = chained(stored, Vec::new(), &[], &mut budget, &Stop::new());
            got.map(|l| (l.is_some(), budget.used()))
        };
        let (made, used) = ask(1000).unwrap();
        assert!(made && used >= 4);
        assert_eq!(ask(used), Ok((true, used)));
        assert!(matches!(ask(used - 1), Err(InsertError::Exhausted(_))));
        let stop = Stop::new();
        stop.set();
        let stored = held(&torus, |_, _| false);
        let got = chained(stored, Vec::new(), &[], &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(InsertError::Stopped)));
    }

    /// A box in uv from `[u0, v0]` to `[u1, v1]`: counter-clockwise, or an opening's way.
    fn boxed([u0, v0]: [f64; 2], [u1, v1]: [f64; 2], opening: bool) -> LoopRecord {
        let mut at = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
        if opening {
            at.reverse();
        }
        let uses = (0..4).map(|k| {
            let [a, b] = [at[k], at[(k + 1) % 4]].map(|[x, y]| Point2::new(x, y));
            EdgeUse::new(
                EdgeId::from_raw(k as u32),
                Sense::Forward,
                UseGeom::Pcurve {
                    curve: Curve2::Line(Line2::new(a, b - a).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                },
            )
        });
        LoopRecord::new(uses.collect())
    }

    /// [`parted`] of `loops` on the wall of a rod, by the places of the loops in each face.
    fn faces_of(loops: &[LoopRecord], units: u64) -> Result<Option<Vec<Vec<usize>>>, InsertError> {
        let rod = Cylinder::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap();
        let sides = [scx_brep::ShellId::from_raw(0); 2];
        let rec = FaceRecord::new(rod.into(), sides, Vec::new());
        let got = parted(loops.to_vec(), &rec, &mut Budget::new(units), &Stop::new())?;
        let place = |l: &LoopRecord| loops.iter().position(|x| x == l).unwrap();
        Ok(got.map(|faces| {
            faces
                .iter()
                .map(|f| f.iter().map(place).collect())
                .collect()
        }))
    }

    /// Two pieces of a wall: each opening goes to the piece it is in, one drawn a turn over too.
    /// One in neither, or on a piece's border, is not placed.
    #[test]
    fn an_opening_goes_with_the_piece_it_is_in() {
        // the wall's own u is a length: once round the rod of 5
        let turn = std::f64::consts::TAU * 5.0;
        let pieces = [
            boxed([0.0, 0.0], [2.0, 4.0], false),
            boxed([3.0, 0.0], [5.0, 4.0], false),
        ];
        let with = |more: &[LoopRecord]| [&pieces[..], more].concat();
        let all = with(&[
            boxed([3.5, 1.0], [4.0, 2.0], true),
            boxed([0.5, 1.0], [1.0, 2.0], true),
            boxed([1.2 + turn, 1.0], [1.4 + turn, 2.0], true),
        ]);
        let want = vec![vec![0, 3, 4], vec![1, 2]];
        assert_eq!(faces_of(&all, 1000), Ok(Some(want)));
        // the order of the loops is the faces' order, whichever comes first
        let turned: Vec<LoopRecord> = all.iter().rev().cloned().collect();
        let want = vec![vec![3, 2], vec![4, 0, 1]];
        assert_eq!(faces_of(&turned, 1000), Ok(Some(want)));
        for off in [
            boxed([2.3, 1.0], [2.7, 2.0], true),
            boxed([2.0, 1.0], [2.5, 2.0], true),
        ] {
            assert_eq!(faces_of(&with(&[off]), 1000), Ok(None));
        }
        assert_eq!(faces_of(&all[2..], 1000), Ok(None));
    }

    /// Every use read is paid for: once for each loop's turn, and a piece's for each opening
    /// asked of it.
    #[test]
    fn the_places_of_the_openings_are_paid_for() {
        let all = [
            boxed([0.0, 0.0], [2.0, 4.0], false),
            boxed([0.5, 1.0], [1.0, 2.0], true),
            boxed([1.2, 1.0], [1.4, 2.0], true),
        ];
        assert_eq!(faces_of(&all, 20), Ok(Some(vec![vec![0, 1, 2]])));
        assert!(matches!(faces_of(&all, 19), Err(InsertError::Exhausted(_))));
    }
}
