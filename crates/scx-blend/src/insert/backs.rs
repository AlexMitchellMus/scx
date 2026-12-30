// Written for solidcorex. Apache-2.0.
//! The roll-ons off a face and back onto it, read off the plan once and asked for by edge and face:
//! every rail and every seam in the round asks. And the faces a face was split into.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};

use super::{BlendFace, InsertError, Plan, spend};
use crate::overflow::{Notched, OverflowPlan};
use crate::plan::Back;

/// Row `PF4306`: the plan's roll-ons off a run's own face and back onto it mid-link
/// ([`crate::plan::Planned::backs`]), and the links that roll over an edge whole
/// ([`OverflowPlan::notched`]).
#[derive(Debug, Default)]
pub(super) struct Backs {
    all: Vec<Back>,
    /// Each one's place, by an edge of its and each of its three faces.
    at: BTreeMap<(EdgeId, FaceId), usize>,
    /// By a rounded edge: the edges its round goes over, and back or whole.
    crossed: BTreeMap<EdgeId, BTreeSet<EdgeId>>,
    boundaries: BTreeSet<EdgeId>,
    /// The faces rolled off and back onto, and those kept.
    sides: BTreeSet<FaceId>,
    /// The faces rolled off and back onto.
    off: BTreeSet<FaceId>,
    /// The links that are over an edge whole, by the face they are on there.
    whole: BTreeMap<FaceId, Vec<Notched>>,
    /// The edges rolled over, each with the face rolled off there.
    over: BTreeSet<(FaceId, EdgeId)>,
}

impl Backs {
    /// Reads `plan` and `rolls`: a unit for each chain, roll-on and link.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's.
    pub(super) fn read(
        body: &Brep,
        plan: &Plan,
        rolls: &OverflowPlan,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut out = Self::default();
        for c in plan.chains() {
            spend(budget, stop)?;
            out.all.extend(c.backs(body, &mut || spend(budget, stop))?);
        }
        for (i, b) in out.all.iter().enumerate() {
            spend(budget, stop)?;
            for f in [b.off, b.onto, b.kept] {
                for e in b.edges {
                    out.at.entry((e, f)).or_insert(i);
                }
            }
            for e in b.edges {
                out.crossed.entry(e).or_default().insert(b.boundary);
            }
            out.boundaries.insert(b.boundary);
            out.off.insert(b.off);
            out.sides.extend([b.off, b.kept]);
            out.over.insert((b.off, b.boundary));
        }
        for n in rolls.notched() {
            spend(budget, stop)?;
            out.crossed.entry(n.edge).or_default().insert(n.far);
            out.whole.entry(n.onto).or_default().push(n);
            out.over.insert((n.off, n.far));
        }
        Ok(out)
    }

    pub(super) fn all(&self) -> &[Back] {
        &self.all
    }

    /// The one that `f` is part of, where `face` is one of its three.
    pub(super) fn of(&self, f: &BlendFace, face: FaceId) -> Option<&Back> {
        if self.at.is_empty() {
            return None;
        }
        let i = (f.edges().iter()).find_map(|e| self.at.get(&(e, face)))?;
        self.all.get(*i)
    }

    /// Whether one goes over the edge `e`.
    pub(super) fn cross(&self, e: EdgeId) -> bool {
        self.boundaries.contains(&e)
    }

    /// Whether one rolls off `face` and back, or stays on it.
    pub(super) fn beside(&self, face: FaceId) -> bool {
        self.sides.contains(&face)
    }

    /// The edges the round of `f` goes over, and back or whole.
    pub(super) fn crossed_by(&self, f: &BlendFace) -> impl Iterator<Item = EdgeId> + '_ {
        let edges = (!self.crossed.is_empty()).then(|| f.edges().iter().collect::<Vec<_>>());
        (edges.into_iter().flatten())
            .filter_map(|e| self.crossed.get(&e))
            .flatten()
            .copied()
    }

    /// Whether one rolls off `face` and back.
    pub(super) fn leave(&self, face: FaceId) -> bool {
        self.off.contains(&face)
    }

    /// The links that are over an edge whole, on `onto` there.
    pub(super) fn whole_on(&self, onto: FaceId) -> &[Notched] {
        self.whole.get(&onto).map_or(&[], Vec::as_slice)
    }

    /// The edges the round goes over off `face`, and back or whole.
    pub(super) fn over_from(&self, face: FaceId) -> impl Iterator<Item = EdgeId> + '_ {
        (self.over.range((face, EdgeId::from_raw(0))..))
            .take_while(move |(f, _)| *f == face)
            .map(|(_, e)| *e)
    }
}

/// Which faces were made of which by the splits at a vertex their boundary passed twice
/// ([`super::Insert::part_at`], [`super::supports_parted`]).
#[derive(Debug, Default)]
pub(super) struct Parted {
    /// By a face split: those made of it, each with its place among all the splits.
    of: BTreeMap<FaceId, Vec<(usize, FaceId)>>,
    splits: usize,
}

impl Parted {
    pub(super) fn split(&mut self, face: FaceId, made: FaceId) {
        self.of.entry(face).or_default().push((self.splits, made));
        self.splits += 1;
    }

    /// The faces that `face` is in after the splits: `face` first, then as they were made. A unit for
    /// each.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's.
    pub(super) fn parts(
        &self,
        face: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FaceId>, InsertError> {
        spend(budget, stop)?;
        let mut parts: Vec<(usize, FaceId)> = Vec::new();
        let mut asked = 0;
        let mut of = Some(face);
        while let Some(f) = of {
            for made in self.of.get(&f).into_iter().flatten() {
                spend(budget, stop)?;
                parts.push(*made);
            }
            of = parts.get(asked).map(|p| p.1);
            asked += 1;
        }
        parts.sort_unstable();
        Ok((core::iter::once(face))
            .chain(parts.into_iter().map(|p| p.1))
            .collect())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// A face parted again and again: each part's own parts, in the order made, for a unit each.
    #[test]
    fn a_part_has_its_own_parts() {
        let f = FaceId::from_raw;
        let mut all = Parted::default();
        for (of, made) in [(1, 7), (2, 8), (7, 3), (1, 9), (3, 4)] {
            all.split(f(of), f(made));
        }
        let ask = |face: u32, units: u64, stop: &Stop| {
            let mut budget = Budget::new(units);
            all.parts(f(face), &mut budget, stop)
                .map(|p| (p, budget.used()))
        };
        for (face, parts) in [
            (1, vec![1, 7, 3, 9, 4]),
            (7, vec![7, 3, 4]),
            (2, vec![2, 8]),
            (5, vec![5]),
        ] {
            let n = parts.len() as u64;
            let want: Vec<FaceId> = parts.into_iter().map(f).collect();
            assert_eq!(ask(face, n, &Stop::new()).unwrap(), (want, n));
            assert!(matches!(
                ask(face, n - 1, &Stop::new()),
                Err(InsertError::Exhausted(_))
            ));
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(ask(1, 9, &stop), Err(InsertError::Stopped)));
    }
}
