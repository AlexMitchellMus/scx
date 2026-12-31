// Written for solidcorex. Apache-2.0.
//! Which round left which edge, where several rounds between the same two faces go all the way
//! round and no other face stands beside them: both mouths of a cross hole, the two edges of a ring
//! cut by a leaning plane (issue 2828).
//!
//! A wall that closes on itself has a seam, and the seam that ended at a round ends, with the round
//! off and the faces moved, at the edge the round left. The seam keeps its id through both steps, so
//! its two ends are told apart by which way it runs, and no curve is compared with another.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EntityChanges, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};

use super::Carried;
use super::feet::pay;
use crate::error::OffsetError;

/// Where the seams that ended at a round end after the move.
#[derive(Debug, Default)]
pub(super) struct Ended(BTreeMap<FaceId, BTreeSet<VertexId>>);

/// Edges end to end, and the vertices they end at ([`super::end_to_end`]).
type Piece = (Vec<EdgeId>, BTreeSet<VertexId>);

impl Ended {
    /// Reads the seams at each of `carried` that shares both its supports with another. A round with
    /// a seam that was cut, or that is gone, is left out: it is not told. A unit is paid for each
    /// round, and for each use, vertex, edge and split looked at.
    ///
    /// # Errors
    ///
    /// Stopped or exhausted.
    pub(super) fn read(
        body: &Brep,
        (moved, edges): (&Brep, &EntityChanges<EdgeId>),
        carried: &[Carried],
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Self, OffsetError> {
        let key = |c: &Carried| {
            let [a, b] = c.supports;
            [a.min(b), a.max(b)]
        };
        let mut sharing: BTreeMap<[FaceId; 2], usize> = BTreeMap::new();
        for c in carried {
            pay((budget, stop))?;
            *sharing.entry(key(c)).or_default() += 1;
        }
        let mut out = Self::default();
        if sharing.values().all(|n| *n < 2) {
            return Ok(out);
        }
        let mut cut: BTreeSet<EdgeId> = BTreeSet::new();
        for s in &edges.split {
            pay((budget, stop))?;
            cut.insert(s.from);
        }
        for c in carried {
            pay((budget, stop))?;
            let several = sharing.get(&key(c)).is_some_and(|n| *n > 1);
            let Some(face) = body.face(c.face).filter(|_| several) else {
                continue;
            };
            let mut seen: BTreeSet<VertexId> = BTreeSet::new();
            let mut ends: BTreeSet<VertexId> = BTreeSet::new();
            let mut told = true;
            for u in face.uses() {
                for v in u.edge().ends() {
                    pay((budget, stop))?;
                    let Some(at) = body.vertex(v).filter(|_| seen.insert(v)) else {
                        continue;
                    };
                    for seam in at.edges() {
                        pay((budget, stop))?;
                        if !is_seam_of(&seam, c.supports) {
                            continue;
                        }
                        let now = Some(seam.id()).filter(|m| !cut.contains(m));
                        match now.and_then(|m| same_end(body, &seam, v, moved, &moved.edge(m)?)) {
                            Some(w) => {
                                ends.insert(w);
                            }
                            None => told = false,
                        }
                    }
                }
            }
            if told && !ends.is_empty() {
                out.0.insert(c.face, ends);
            }
        }
        Ok(out)
    }

    /// The one of `pieces` that the round `f` left: every seam that ended at `f` ends on it. `None`
    /// where no seam tells.
    pub(super) fn piece(&self, f: FaceId, pieces: &[Piece]) -> Option<usize> {
        let ends = self.0.get(&f)?;
        pieces.iter().position(|(_, on)| ends.is_subset(on))
    }

    /// Whether edge `e` is of the one of `pieces` that the round `f` left; `None` as [`Self::piece`].
    pub(super) fn left(&self, f: FaceId, pieces: &[Piece], e: EdgeId) -> Option<bool> {
        let own = self.piece(f, pieces)?;
        Some(pieces.get(own)?.0.contains(&e))
    }
}

/// Whether both uses of `edge` are on one of `faces`.
fn is_seam_of(edge: &Edge<'_>, faces: [FaceId; 2]) -> bool {
    let mut fins = edge.fins().map(|n| n.face);
    let (a, b, none) = (fins.next(), fins.next(), fins.next());
    a.is_some_and(|a| faces.contains(&a)) && a == b && none.is_none()
}

/// The end of `now`, the seam `was` after the move, that is `v`'s: the ends keep their order along the
/// seam, which is written the same way or the other way round. `None` for a seam that closes on
/// itself, or whose ends lie square to where they lay.
fn same_end(
    body: &Brep,
    was: &Edge<'_>,
    v: VertexId,
    moved: &Brep,
    now: &Edge<'_>,
) -> Option<VertexId> {
    let ([a, b], [p, q]) = (was.ends(), now.ends());
    if a == b || p == q {
        return None;
    }
    let along = body.vertex(b)?.point() - body.vertex(a)?.point();
    let new = moved.vertex(q)?.point() - moved.vertex(p)?.point();
    let way = along.dot(new);
    if way > 0.0 {
        Some(if v == a { p } else { q })
    } else if way < 0.0 {
        Some(if v == a { q } else { p })
    } else {
        None
    }
}
