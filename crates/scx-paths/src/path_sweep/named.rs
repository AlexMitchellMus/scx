// Written for solidcorex. Apache-2.0.
//! The faces of a skinned sweep by the profile's segments and the path's pieces
//! ([`PathSwept::faces`](super::PathSwept::faces)).
//!
//! Each route of the skin knows its walls as it makes them: which segments of the profile a wall
//! runs over, and between which two sections. [`Parts`] holds them so, by the fractions of the
//! path those sections stand at, and follows them through the Boolean or the stitch that makes the
//! body. Only then are they put at the caller's own numbers: a segment's by [`Given`], a piece's by
//! the part of the path it takes.

use std::collections::BTreeSet;

use scx_brep::{Changes, FaceId, KeptIndex, Operand};
use scx_make::loft::{LoftFaces, LoftSheet};
use scx_make::{SweepFaces, Wall};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_planar::{Segment, SourceMap};

use super::{PathSweepCause, paid};

/// The part of the path's length a wall and a piece of the path must share for the piece to name
/// the wall, where neither holds the other's middle. Both end at joints whose fractions are the
/// same sums, so this only passes over rounding.
const SHARED: f64 = 1.0e-9;

/// Which of the caller's segments each segment of the profile skinned was made of.
pub(super) struct Given {
    loops: Vec<GivenLoop>,
}

/// One loop of [`Given`].
struct GivenLoop {
    /// For each segment, in the order the profile skinned holds them, the segments given.
    of: Vec<Vec<usize>>,
    /// Whether the loop runs the other way from the one given.
    turned: bool,
    /// How many segments were given.
    count: usize,
}

impl Given {
    /// A profile as `maps` say, a map a loop.
    pub(super) fn new(maps: &[&SourceMap]) -> Self {
        let of = |map: &&SourceMap| GivenLoop {
            of: (0..)
                .map_while(|k| map.given_index(k).map(|g| vec![g]))
                .collect(),
            turned: map.turned(),
            count: map.given_len(),
        };
        Self {
            loops: maps.iter().map(of).collect(),
        }
    }

    /// The profile with runs of its segments made one: `given` as
    /// [`Straightened::given`](scx_make::Straightened::given), `maps` the new region's.
    pub(super) fn merged(&mut self, given: &[Vec<Vec<usize>>], maps: &[&SourceMap]) {
        for ((l, of), map) in self.loops.iter_mut().zip(given).zip(maps) {
            l.of.clone_from(of);
            l.turned = map.turned();
        }
    }

    /// The profile with each whole circle as its two halves ([`scx_make::halves`]), `before` its
    /// loops as they were.
    pub(super) fn halved(&mut self, before: &[&[Segment]]) {
        for (l, segments) in self.loops.iter_mut().zip(before) {
            let of = core::mem::take(&mut l.of);
            for (given, s) in of.into_iter().zip(*segments) {
                if matches!(s, Segment::Circle { .. }) {
                    l.of.push(given.clone());
                }
                l.of.push(given);
            }
        }
    }
}

/// A face of a wall.
#[derive(Debug, Clone)]
struct Part {
    face: FaceId,
    /// The profile's loop, the outer one first.
    of: usize,
    /// The segments of the loop it runs over, as the profile skinned holds them.
    segments: Vec<usize>,
    /// The fractions of the path it runs between; round a closed path the second may be past 1.
    over: [f64; 2],
}

/// The faces of a skin, or of one of the bodies it is put together from.
#[derive(Debug, Clone, Default)]
pub(super) struct Parts {
    /// The cap at the path's start.
    pub(super) start: Vec<FaceId>,
    /// The cap at its end.
    pub(super) end: Vec<FaceId>,
    walls: Vec<Part>,
}

impl Parts {
    /// The walls of loop `of` lofted through sections, cut into faces at the fractions `at`: the
    /// first section's, each cut's and the last one's.
    pub(super) fn lofted(of: usize, faces: &LoftFaces, at: &[f64]) -> Self {
        let first = faces.sources.first().map_or(&[][..], Vec::as_slice);
        let columns = faces.walls.iter().copied().zip(first.iter().cloned());
        Self::walls(of, &columns.collect::<Vec<_>>(), at)
    }

    /// As [`Parts::lofted`] for a sheet, whose curve `c` runs over the segments `runs[c]`.
    pub(super) fn sheet(of: usize, sheet: &LoftSheet, runs: &[Vec<usize>], at: &[f64]) -> Self {
        let mut columns = Vec::with_capacity(sheet.faces.len());
        for f in &sheet.faces {
            let first = f.sources.iter().filter(|c| c.section == 0);
            let over = first.filter_map(|c| runs.get(c.curve)).flatten().copied();
            columns.push((f.face, over.collect()));
        }
        Self::walls(of, &columns, at)
    }

    /// A cap's faces alone.
    pub(super) fn cap(faces: Vec<FaceId>, at_end: bool) -> Self {
        let mut out = Self::default();
        *(if at_end { &mut out.end } else { &mut out.start }) = faces;
        out
    }

    /// `columns`, each wall's faces one after another from the first section to the last: the order
    /// the loft promises ([`LoftFaces::walls`], [`LoftSheet::faces`]). Where a wall has not a face for
    /// each stretch between the cuts, none is told and each of its faces is named all the way.
    fn walls(of: usize, columns: &[(FaceId, Vec<usize>)], at: &[f64]) -> Self {
        let (Some(&from), Some(&to)) = (at.first(), at.last()) else {
            return Self::default();
        };
        let stretches = at.len() - 1;
        let mut walls = Vec::with_capacity(columns.len());
        for wall in columns.chunk_by(|a, b| a.1 == b.1) {
            let told = stretches > 0 && wall.len() % stretches == 0;
            for (i, (face, segments)) in wall.iter().enumerate() {
                let k = if told { i % stretches } else { 0 };
                let over = match (at.get(k), at.get(k + 1)) {
                    (Some(&a), Some(&b)) if told => [a, b],
                    _ => [from, to],
                };
                walls.push(Part {
                    face: *face,
                    of,
                    segments: segments.clone(),
                    over,
                });
            }
        }
        Self {
            walls,
            ..Self::default()
        }
    }

    /// The faces of the body made of `bodies`, the first the one edited and each an operand by its
    /// place, once `changes` are done to them.
    pub(super) fn combined(
        bodies: Vec<Self>,
        changes: &Changes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, PathSweepCause> {
        let went = changes.faces.kept_index(|n| paid(n, budget, stop))?;
        let mut out = Self::default();
        for (body, operand) in bodies.into_iter().zip(0..) {
            paid(1 + body.walls.len(), budget, stop)?;
            let went = |f: FaceId| of_body(&went, Operand::from_raw(operand), f);
            out.start.extend(body.start.into_iter().flat_map(went));
            out.end.extend(body.end.into_iter().flat_map(went));
            for part in body.walls {
                out.walls
                    .extend(went(part.face).into_iter().map(|face| Part {
                        face,
                        ..part.clone()
                    }));
            }
        }
        Ok(out)
    }

    /// The record of them: `pieces` the fractions of the path each of its pieces takes, a piece
    /// that takes several stretches with them in the order it runs through them.
    pub(super) fn record(
        mut self,
        given: &Given,
        pieces: &[Vec<[f64; 2]>],
        basis: Option<Basis>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<SweepFaces, PathSweepCause> {
        let segments: usize = given.loops.iter().map(|l| l.count).sum();
        paid(pieces.len() * (1 + segments), budget, stop)?;
        paid(self.walls.len(), budget, stop)?;
        // along the path, and within one stretch of it in the order the loop was given
        let place = |p: &Part| {
            let k = p.segments.first().copied().unwrap_or(0);
            let turned = given.loops.get(p.of).filter(|l| l.turned);
            turned.map_or(k, |l| l.of.len().saturating_sub(k + 1))
        };
        self.walls.sort_by(|a, b| {
            let along = a.over[0].total_cmp(&b.over[0]);
            along.then_with(|| place(a).cmp(&place(b)))
        });
        let along = Along::new(&self.walls);
        let mut walls = Vec::with_capacity(pieces.len());
        for piece in pieces {
            let mut faces: Vec<Vec<Vec<FaceId>>> = (given.loops.iter())
                .map(|l| vec![Vec::new(); l.count])
                .collect();
            let mut seen = BTreeSet::new();
            for &stretch in piece {
                for part in along.over(stretch, budget, stop)? {
                    let (Some(l), Some(to)) = (given.loops.get(part.of), faces.get_mut(part.of))
                    else {
                        continue;
                    };
                    for of in part.segments.iter().filter_map(|&k| l.of.get(k)) {
                        paid(1 + of.len(), budget, stop)?;
                        for &g in of {
                            if let Some(named) = to.get_mut(g)
                                && seen.insert((part.of, g, part.face))
                            {
                                named.push(part.face);
                            }
                        }
                    }
                }
            }
            let walls_of = |l: Vec<Vec<FaceId>>| l.into_iter().map(wall_of).collect();
            walls.push(faces.into_iter().map(walls_of).collect());
        }
        Ok(SweepFaces {
            start: each_once(self.start),
            end: each_once(self.end),
            walls,
            corners: Vec::new(),
            basis,
            warnings: Vec::new(),
        })
    }
}

/// Walls in the order they begin, to be asked for by a stretch of the path.
struct Along<'a> {
    walls: &'a [Part],
    /// How far along the path each wall and those before it reach.
    reach: Vec<f64>,
}

impl<'a> Along<'a> {
    fn new(walls: &'a [Part]) -> Self {
        let mut far = f64::NEG_INFINITY;
        let reach = walls.iter().map(|p| {
            far = far.max(p.over[1]);
            far
        });
        Self {
            reach: reach.collect(),
            walls,
        }
    }

    /// The walls `stretch` has a part of ([`shares`]) in the order it comes to them: one that runs
    /// on over the start of a closed path comes before those that begin after the start.
    fn over(
        &self,
        stretch: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<&'a Part>, PathSweepCause> {
        let mut met: Vec<(f64, &Part)> = Vec::new();
        for round in [1.0, 0.0] {
            let [from, to] = stretch.map(|u| u + round);
            let first = self.reach.partition_point(|&r| r < from);
            let end = self.walls.partition_point(|p| p.over[0] <= to);
            let near = self.walls.get(first..end).unwrap_or_default();
            paid(1 + near.len(), budget, stop)?;
            let of = near.iter().filter(|p| shares([from, to], p.over));
            met.extend(of.map(|p| (p.over[0] - round, p)));
        }
        met.sort_by(|a, b| a.0.total_cmp(&b.0));
        Ok(met.into_iter().map(|(_, p)| p).collect())
    }
}

/// What the face `f` of the body `operand` went to: the first is the one edited, whose faces go by
/// their own numbers too.
fn of_body(went: &KeptIndex<FaceId>, operand: Operand, f: FaceId) -> Vec<FaceId> {
    let own = (operand.raw() == 0).then(|| went.of(f));
    let own = own.into_iter().flatten();
    each_once(own.chain(went.of_operand(operand, f)).collect())
}

/// `faces`, each the first time it comes.
fn each_once(mut faces: Vec<FaceId>) -> Vec<FaceId> {
    let mut seen = BTreeSet::new();
    faces.retain(|&f| seen.insert(f));
    faces
}

/// The wall of a segment that `faces` are left of: none where the rest of the body took it.
fn wall_of(faces: Vec<FaceId>) -> Wall {
    match *faces.as_slice() {
        [] => Wall::Buried,
        [f] => Wall::Face(f),
        [before, after] => Wall::Split { before, after },
        _ => Wall::Pieces(faces),
    }
}

/// Whether the stretch of the path between the fractions `piece` has a part of the wall `over`: they
/// share more than [`SHARED`], or one holds the other's middle, as a piece shorter than that does.
fn shares(piece: [f64; 2], over: [f64; 2]) -> bool {
    let middle = |[a, b]: [f64; 2]| 0.5 * (a + b);
    let holds = |[a, b]: [f64; 2], x: f64| a <= x && x <= b;
    let shared = piece[1].min(over[1]) - piece[0].max(over[0]);
    shared > SHARED || holds(over, middle(piece)) || holds(piece, middle(over))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// Walls of one segment over the fractions `at`, numbered from 0 on.
    fn walls(at: &[[f64; 2]]) -> Vec<Part> {
        let part = |(k, &over): (u32, &[f64; 2])| Part {
            face: FaceId::from_raw(k),
            of: 0,
            segments: vec![0],
            over,
        };
        (0..).zip(at).map(part).collect()
    }

    /// The numbers of the walls a stretch names.
    fn named(walls: &[Part], stretch: [f64; 2]) -> Vec<u32> {
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let over = Along::new(walls).over(stretch, budget, &stop).unwrap();
        over.iter().map(|p| p.face.raw()).collect()
    }

    /// A piece names a wall over it, beside it at a joint it does not, and round the end of a
    /// closed path it does again.
    #[test]
    fn a_piece_names_the_walls_it_shares_a_part_with() {
        let piece = [0.25, 0.5];
        for (over, yes) in [
            ([0.0, 1.0], true),
            ([0.375, 0.75], true),
            ([0.5, 0.75], false),
            ([0.0, 0.25], false),
            ([0.75, 1.375], true),
            ([0.75, 1.25], false),
        ] {
            let held = named(&walls(&[over]), piece);
            assert_eq!(!held.is_empty(), yes, "{over:?}");
        }
        // a piece shorter than the rounding passed over is on the wall about it
        assert!(shares([0.5, 0.5 + 1.0e-12], [0.25, 0.75]));
    }

    /// A stretch comes first to the wall over the start of a closed path, and names one that runs
    /// all the way round at both of its ends, for the record to take once.
    #[test]
    fn walls_are_named_in_the_order_they_are_met() {
        let round = walls(&[[0.25, 0.5], [0.5, 0.75], [0.75, 1.25]]);
        let once = |stretch| {
            let mut all = named(&round, stretch);
            all.dedup();
            all
        };
        assert_eq!(once([0.0, 0.6]), [2, 0, 1]);
        assert_eq!(once([0.6, 1.0]), [1, 2]);
        assert_eq!(once([0.0, 1.0]), [2, 0, 1, 2]);
    }

    /// A path of `n` pieces with a wall of its own on each.
    fn piecewise(n: usize, budget: &mut Budget, stop: &Stop) -> Result<SweepFaces, PathSweepCause> {
        let share =
            |k: usize| f64::from(u32::try_from(k).unwrap()) / f64::from(u32::try_from(n).unwrap());
        let at: Vec<[f64; 2]> = (0..n).map(|k| [share(k), share(k + 1)]).collect();
        let given = Given {
            loops: vec![GivenLoop {
                of: vec![vec![0]],
                turned: false,
                count: 1,
            }],
        };
        let parts = Parts {
            walls: walls(&at),
            ..Parts::default()
        };
        let pieces: Vec<Vec<[f64; 2]>> = at.iter().map(|&s| vec![s]).collect();
        parts.record(&given, &pieces, None, budget, stop)
    }

    /// The names are paid for as the path grows, four times for four times the pieces, and a grant
    /// one short, or a stop, comes out as itself.
    #[test]
    fn naming_is_paid_for_and_stops() {
        let cost = |n: usize| {
            let mut budget = Budget::unlimited();
            let faces = piecewise(n, &mut budget, &Stop::new()).unwrap();
            for (k, piece) in (0..).zip(&faces.walls) {
                assert_eq!(piece, &[[Wall::Face(FaceId::from_raw(k))]]);
            }
            budget.used()
        };
        let (one, four) = (cost(250), cost(1000));
        assert!(four <= 4 * one + 8, "{one} {four}");
        piecewise(250, &mut Budget::new(one), &Stop::new()).unwrap();
        for grant in [0, one / 2, one - 1] {
            let short = piecewise(250, &mut Budget::new(grant), &Stop::new());
            assert!(
                matches!(
                    short,
                    Err(PathSweepCause::Make(scx_make::MakeError::Loft(
                        scx_make::loft::LoftError::Exhausted(_)
                    )))
                ),
                "{grant}: {short:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let stopped = piecewise(250, &mut Budget::unlimited(), &stop);
        assert!(stopped.is_err_and(|e| format!("{e:?}").contains("Stopped")));
    }
}
