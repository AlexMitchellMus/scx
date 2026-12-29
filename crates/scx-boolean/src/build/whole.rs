// Written for solidcorex. Apache-2.0.
//! A merged group that covers its whole surface, its pieces held in frames of their own: the
//! seam its face keeps, chosen from the group's edges before its loops are walked (PF11801).
//!
//! Two halves of a ball, each its own turn, close it. Each turn starts its ball's angle at its
//! own first side, so the pieces share no uv and no twin shows by its places that it lies a
//! period from the other ([`super::Seams::KeptOnNet`] reads that of pieces in one frame).
//! Walked across every edge inside, such a group keeps no loop but its passes of the poles.
//!
//! The pin merges the pieces and puts the surface's own seam back across the face
//! (`complete_merged_face_seam`). Here the seam is made of edges the group already has, which are
//! exact: a run of edges inside from the survivor's one pole to its other, the shortest, and one
//! by the survivor's own seam line before any other. That line is a preference alone, read at the
//! middle of each use: it chooses among runs that all serve, and says nothing of where the rest
//! of an edge lies. The walk keeps them as slits, each used
//! both ways, and the exact writer places their two uses a period apart, wherever round the
//! surface they lie, as it does for [`handles`](super::handles).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};

use super::{at_period_seam, is_collapsed, use_mid};
use crate::error::BooleanError;
use crate::imprint::Imprint;

/// The steps between two looks at the stop flag.
const POLL: usize = 1024;

/// The looks a unit pays for.
const LOOKS: usize = 64;

/// Pays for a walk a step at a time, each before it is taken, and looks at the stop flag at the
/// first and every [`POLL`] after it.
pub(super) struct Pace<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    taken: usize,
    looked: usize,
}

impl<'a> Pace<'a> {
    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            taken: 0,
            looked: 0,
        }
    }

    /// # Errors
    ///
    /// [`BooleanError::Exhausted`]: one unit; [`BooleanError::Cancelled`].
    pub(super) fn step(&mut self) -> Result<(), BooleanError> {
        if self.taken.is_multiple_of(POLL) {
            self.stop.check()?;
        }
        self.budget.charge(1)?;
        self.taken += 1;
        Ok(())
    }

    /// Pays for a bare look at a record, which every merge takes at each of its uses: a unit
    /// before each [`LOOKS`]th, the stop flag looked at then and at the first. So a walk of fewer
    /// is not billed, and none goes on for more than that unpaid.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`]; [`BooleanError::Cancelled`].
    pub(super) fn look(&mut self) -> Result<(), BooleanError> {
        if self.looked.is_multiple_of(LOOKS) {
            self.stop.check()?;
        }
        self.looked += 1;
        if self.looked.is_multiple_of(LOOKS) {
            self.budget.charge(1)?;
        }
        Ok(())
    }
}

/// The edges a merged group's faces use, read once for every question [`splice`](super::splice)
/// asks of them.
pub(super) struct Group {
    /// The edges used once each by two faces of the group.
    inside: BTreeSet<EdgeId>,
    /// The vertices the group passes along a collapsed edge.
    poles: BTreeSet<VertexId>,
    /// Whether every use is of an edge inside or of a collapsed edge.
    closes: bool,
}

/// Who uses an edge.
#[derive(Clone, Copy)]
enum Users {
    One(FaceId),
    Two,
    /// One face twice, or more than two uses.
    Other,
}

impl Group {
    /// Reads the uses of the group `faces`.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`]: a look ([`Pace::look`]) for each face, use and edge and for
    /// the end of each face's uses, before it is read; [`BooleanError::Cancelled`].
    pub(super) fn read(
        m: &Imprint,
        faces: &[FaceId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let uses = |f: FaceId| {
            let loops = &m.draft.face(f)?.record().loops;
            Some(loops.iter().flat_map(|l| &l.uses).map(|u| u.edge))
        };
        let pole = |e: EdgeId| {
            is_collapsed(m, e)
                .then(|| m.draft.edge(e).map(|v| v.geometry().ends[0]))
                .flatten()
        };
        Self::of(faces, uses, pole, &mut Pace::new(budget, stop))
    }

    /// The group of `faces`, whose `uses` name their edges (`None` for a face that is not there),
    /// `pole` the vertex of a collapsed one.
    fn of<I: Iterator<Item = EdgeId>>(
        faces: &[FaceId],
        uses: impl Fn(FaceId) -> Option<I>,
        pole: impl Fn(EdgeId) -> Option<VertexId>,
        pace: &mut Pace<'_>,
    ) -> Result<Self, BooleanError> {
        let mut users: BTreeMap<EdgeId, Users> = BTreeMap::new();
        let mut group = Self {
            inside: BTreeSet::new(),
            poles: BTreeSet::new(),
            closes: true,
        };
        for &f in faces {
            pace.look()?;
            let Some(mut edges) = uses(f) else {
                group.closes = false;
                continue;
            };
            loop {
                pace.look()?;
                let Some(e) = edges.next() else {
                    break;
                };
                users
                    .entry(e)
                    .and_modify(|by| {
                        *by = match *by {
                            Users::One(g) if g != f => Users::Two,
                            _ => Users::Other,
                        }
                    })
                    .or_insert(Users::One(f));
            }
        }
        for (e, by) in users {
            pace.look()?;
            if let Some(v) = pole(e) {
                group.poles.insert(v);
            } else if matches!(by, Users::Two) {
                group.inside.insert(e);
            } else {
                group.closes = false;
            }
        }
        Ok(group)
    }

    /// The edges used once each by two faces of the group, a pole's aside: those inside it a
    /// slit may keep ([`splice`](super::splice)).
    pub(super) const fn inside(&self) -> &BTreeSet<EdgeId> {
        &self.inside
    }

    /// Whether every use in the group's loops is of an edge [`inside`](Self::inside) it or of a
    /// collapsed edge (a pole): the group then covers its whole surface.
    pub(super) const fn closes(&self) -> bool {
        self.closes
    }

    /// The slits of this group of `faces`, which [`closes`](Self::closes), from pole to pole of
    /// `survivor`'s surface (one axis for every piece's frame); `None` where its pieces do not
    /// pass two poles, or no run of edges inside joins them.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`]: a unit for each face and use looked at, each edge laid out,
    /// and each step of a search, before it is taken; [`BooleanError::Cancelled`].
    pub(super) fn slits(
        &self,
        m: &Imprint,
        faces: &[FaceId],
        survivor: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<BTreeSet<EdgeId>>, BooleanError> {
        let mut poles = self.poles.iter().copied();
        let (Some(from), Some(to), None) = (poles.next(), poles.next(), poles.next()) else {
            return Ok(None);
        };
        let Some(first) = m.draft.face(survivor) else {
            return Ok(None);
        };
        let surface = first.surface();
        let mut pace = Pace::new(budget, stop);
        // The edges by the survivor's seam line, as the pieces written in its own uv place their
        // middles: preferred, not proved to lie on it.
        let mut by_line: BTreeSet<EdgeId> = BTreeSet::new();
        for &f in faces {
            pace.step()?;
            let Some(view) = m.draft.face(f).filter(|v| v.surface() == surface) else {
                continue;
            };
            for u in view.record().loops.iter().flat_map(|l| &l.uses) {
                pace.step()?;
                if self.inside.contains(&u.edge)
                    && use_mid(&u.geom).is_some_and(|p| at_period_seam(surface, p))
                {
                    by_line.insert(u.edge);
                }
            }
        }
        let ends = |e: EdgeId| m.draft.edge(e).map(|v| v.geometry().ends);
        preferred(&by_line, &self.inside, ends, [from, to], &mut pace)
    }
}

/// The shortest run between two vertices of the edges `first`, or where those have none, of `all`.
fn preferred(
    first: &BTreeSet<EdgeId>,
    all: &BTreeSet<EdgeId>,
    ends: impl Fn(EdgeId) -> Option<[VertexId; 2]>,
    between: [VertexId; 2],
    pace: &mut Pace<'_>,
) -> Result<Option<BTreeSet<EdgeId>>, BooleanError> {
    match run(first, &ends, between, pace)? {
        Some(path) => Ok(Some(path)),
        None => run(all, &ends, between, pace),
    }
}

/// The shortest run of `edges` between two vertices, searched breadth first in the edges' order.
fn run(
    edges: &BTreeSet<EdgeId>,
    ends: impl Fn(EdgeId) -> Option<[VertexId; 2]>,
    [from, to]: [VertexId; 2],
    pace: &mut Pace<'_>,
) -> Result<Option<BTreeSet<EdgeId>>, BooleanError> {
    let mut beside: BTreeMap<VertexId, Vec<(EdgeId, VertexId)>> = BTreeMap::new();
    for &e in edges {
        pace.step()?;
        let Some([a, b]) = ends(e) else {
            continue;
        };
        beside.entry(a).or_default().push((e, b));
        beside.entry(b).or_default().push((e, a));
    }
    // The edge each vertex was reached by, and from where.
    let mut came: BTreeMap<VertexId, (EdgeId, VertexId)> = BTreeMap::new();
    let mut next = VecDeque::from([from]);
    while let Some(v) = next.pop_front() {
        for &(e, w) in beside.get(&v).into_iter().flatten() {
            pace.step()?;
            if w != from && !came.contains_key(&w) {
                came.insert(w, (e, v));
                next.push_back(w);
            }
        }
    }
    let mut path = BTreeSet::new();
    let mut at = to;
    while at != from {
        pace.step()?;
        let Some(&(e, v)) = came.get(&at) else {
            return Ok(None);
        };
        path.insert(e);
        at = v;
    }
    Ok(Some(path))
}

#[cfg(test)]
#[path = "whole/tests.rs"]
mod tests;
