// Written for solidcorex. Apache-2.0.
//! The asked edges whose rounds hang together (row `PF10347`): those that share a vertex where no
//! saddle corner parts them. Their rounds close on each other there, so they are built in one
//! pass ([`super::saddle`]).
//!
//! Every step is charged and polls the stop. [`Picks::read`] takes each asked edge once and
//! each of its vertices' edges once. [`Picks::groups`] walks each group once for one set of
//! corners, an edge in at most three steps for itself and its ends and a vertex's asked edges once.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};

use crate::InsertError;
use crate::plan::{Bend, Plan};

/// One unit of work, and a look at the stop.
fn step(budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check()?;
    budget.charge(1)?;
    Ok(())
}

/// The asked edges of a plan, each with its bend, and those at each vertex, in the vertex's
/// order.
pub(super) struct Picks {
    bend: BTreeMap<EdgeId, Bend>,
    at: BTreeMap<VertexId, Vec<EdgeId>>,
}

/// Asked edges whose rounds hang together, in the order they were reached.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Group {
    pub(super) edges: Vec<EdgeId>,
    pub(super) kind: Kind,
}

/// Whether a [`Group`] can go first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Kind {
    /// It can, whole.
    Together,
    /// It reaches an edge that goes after a saddle corner's odd one.
    Waits,
    /// It holds rounds of both bends, which passes of their own build (`crate::mixed`).
    BothBends,
}

impl Picks {
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn read(
        body: &Brep,
        plan: &Plan,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut bend = BTreeMap::new();
        for c in plan.chains() {
            for e in c.chain().links().iter().flat_map(|l| l.pieces().iter()) {
                step(budget, stop)?;
                bend.entry(e).or_insert_with(|| c.bend());
            }
        }
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for &e in bend.keys() {
            for v in ends(body, e) {
                if at.contains_key(&v) {
                    continue;
                }
                let mut here = Vec::new();
                for o in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                    step(budget, stop)?;
                    if bend.contains_key(&o.id()) {
                        here.push(o.id());
                    }
                }
                at.insert(v, here);
            }
        }
        Ok(Self { bend, at })
    }

    /// The groups of the edges `from`, each once, in the order of `from`. Nothing is reached
    /// through a vertex of `apart` or past an edge of `waits`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn groups(
        &self,
        body: &Brep,
        from: impl IntoIterator<Item = EdgeId>,
        apart: &BTreeSet<VertexId>,
        waits: &BTreeSet<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Group>, InsertError> {
        // an edge that waits ends every group that reaches it, so it belongs to none
        let mut grouped: BTreeSet<EdgeId> = BTreeSet::new();
        let mut out = Vec::new();
        for e in from {
            step(budget, stop)?;
            if grouped.contains(&e) {
                continue;
            }
            let group = self.group(body, e, apart, waits, budget, stop)?;
            grouped.extend(group.edges.iter().filter(|e| !waits.contains(e)));
            out.push(group);
        }
        Ok(out)
    }

    fn group(
        &self,
        body: &Brep,
        from: EdgeId,
        apart: &BTreeSet<VertexId>,
        waits: &BTreeSet<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Group, InsertError> {
        let mut edges = vec![from];
        let mut reached = BTreeSet::from([from]);
        let mut passed: BTreeSet<VertexId> = BTreeSet::new();
        let (mut waiting, mut both) = (false, false);
        let mut i = 0;
        while let Some(&e) = edges.get(i) {
            i += 1;
            step(budget, stop)?;
            both |= self.bend.get(&e) != self.bend.get(&from);
            if waits.contains(&e) {
                waiting = true;
                continue;
            }
            for v in ends(body, e).filter(|v| !apart.contains(v)) {
                step(budget, stop)?;
                if !passed.insert(v) {
                    continue;
                }
                for &o in self.at.get(&v).into_iter().flatten() {
                    step(budget, stop)?;
                    if reached.insert(o) {
                        edges.push(o);
                    }
                }
            }
        }
        let kind = match (both, waiting) {
            (true, _) => Kind::BothBends,
            (false, true) => Kind::Waits,
            (false, false) => Kind::Together,
        };
        Ok(Group { edges, kind })
    }

    /// Adds to `first` every asked edge that hangs together with one of it, but over the
    /// vertices `apart`. `Err` holds a vertex where rounds of both bends would come in with it:
    /// such a corner is built by passes of its own.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn with_hung(
        &self,
        body: &Brep,
        mut first: Vec<EdgeId>,
        apart: &BTreeSet<VertexId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Vec<EdgeId>, VertexId>, InsertError> {
        let leads: BTreeSet<EdgeId> = first.iter().copied().collect();
        let mut reached = leads.clone();
        let mut passed: BTreeSet<VertexId> = BTreeSet::new();
        let mut i = 0;
        while let Some(&e) = first.get(i) {
            i += 1;
            step(budget, stop)?;
            for v in ends(body, e).filter(|v| !apart.contains(v)) {
                step(budget, stop)?;
                if !passed.insert(v) {
                    continue;
                }
                let (mut added, mut both) = (false, false);
                for &o in self.at.get(&v).into_iter().flatten() {
                    step(budget, stop)?;
                    added |= !leads.contains(&o);
                    both |= self.bend.get(&o) != self.bend.get(&e);
                    if reached.insert(o) {
                        first.push(o);
                    }
                }
                if added && both {
                    return Ok(Err(v));
                }
            }
        }
        Ok(Ok(first))
    }
}

/// The vertices of `e`.
pub(super) fn ends(body: &Brep, e: EdgeId) -> impl Iterator<Item = VertexId> {
    let ends = body.edge(e).map(scx_brep::Edge::ends);
    ends.into_iter().flatten()
}
